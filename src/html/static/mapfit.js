// html/static/mapfit.js
//
// The size of a map's window on its page (MAP.291): a map's viewport takes the whole width of its column, and its height
// is what the browser window has left under the things above it (the header, the search) and above the things under it
// (the toolbar), never less than `min`. So the shape of the viewport follows the shape of the window (wide in a wide
// window, tall in a tall one, with no fixed aspect ratio) and the renderer follows the viewport (mapcore.js
// watchResize). `fitHeight` is the pure part; `watchWindowFit` keeps one viewport fitted. Any page that gives a map a
// window of its own can use it (UX.142: every viewer scales to its window). Tests: tests/js/mapfit.test.mjs.

// The least height of a map's viewport, and the gap kept between it and the toolbar under it, pixels.
export const MIN_HEIGHT_PX = 320;
export const GAP_PX = 16;
// MAP.350: a map that fills the window takes this share of the window's height (what a held header leaves of it); the rest
// is split evenly above and below it. Boss: always 95% of the window, however the window is sized.
export const FILL_SHARE = 0.95;
// How far (pixels) the page may be from the aligned place and still count as there, so a rounding does not scroll it again and again.
const ALIGN_TOLERANCE_PX = 2;

// The height in pixels a viewport whose top edge lies `top` pixels down the page (not the window) may take in a window
// `windowHeight` tall when `below` pixels of toolbar follow it: the rest of the window, kept at or above `min`.
export function fitHeight(windowHeight, top, below, options) {
  const min = options && options.min !== undefined ? options.min : MIN_HEIGHT_PX;
  const gap = options && options.gap !== undefined ? options.gap : GAP_PX;
  const room = windowHeight - top - below - gap;
  return Math.max(min, Math.round(Number.isFinite(room) ? room : min));
}

// MAP.350: the height of a map that fills its browser window: `FILL_SHARE` (95%) of the window's height less what a header held at the top
// of the window covers (`options.covered`, pixels), kept at or above `min`. TEST.634: when the map has a row of its own above it that stays in view (the
// Galaxy Map's Go to row), the row and the map are the block that fills the window, so the map is the share less the `options.above` pixels the row
// (and what lies between it and the map) takes.
export function fillHeight(windowHeight, options) {
  const min = options && options.min !== undefined ? options.min : MIN_HEIGHT_PX;
  const share = options && options.share !== undefined ? options.share : FILL_SHARE;
  const covered = options && Number.isFinite(options.covered) ? options.covered : 0;
  const above = options && Number.isFinite(options.above) ? Math.max(0, options.above) : 0;
  const room = (windowHeight - covered) * share - above;
  return Math.max(min, Math.round(Number.isFinite(room) ? room : min));
}

// The margin above (and below) a map, or a block of a row and a map, of `height` pixels in a window `windowHeight` tall under `covered` pixels of header: half of what it leaves.
export function fillBuffer(windowHeight, height, covered) {
  const room = (windowHeight - (Number.isFinite(covered) ? covered : 0) - height) / 2;
  return Number.isFinite(room) ? Math.max(0, Math.round(room)) : 0;
}

// MAP.350: where to scroll the page (pixels down it) so a map (TEST.634: or the block of a row and a map) whose top edge is `top` pixels down the page has `buffer` pixels of window
// above it under what a header held at the top of the window covers, or null when it is there already (or the page cannot be scrolled that far; `maxScroll` is the farthest it goes).
export function alignScroll(top, scrollY, maxScroll, options) {
  const buffer = options && options.buffer !== undefined ? options.buffer : 0;
  if (![top, scrollY, maxScroll].every(Number.isFinite)) return null;
  const covered = options && Number.isFinite(options.covered) ? options.covered : 0;
  const wanted = Math.max(0, Math.min(maxScroll, Math.round(top - covered - buffer)));
  return Math.abs(wanted - scrollY) <= ALIGN_TOLERANCE_PX ? null : wanted;
}

// TEST.599: whether the reader has pressed a key, a mouse button or a finger or turned the wheel on this page. The page is then theirs: a map that fills its window does not scroll it,
// not even one built later (the 3D system view is built when its data has come, which on a slow machine is after the reader's first Tab; the scroll it made then left the focused skip
// link above the window).
let readerActed = false;
const READER_EVENTS = ["keydown", "pointerdown", "wheel", "touchstart"];
if (typeof window !== "undefined" && window.addEventListener) {
  READER_EVENTS.forEach(function (type) { window.addEventListener(type, function () { readerActed = true; }, { passive: true, capture: true }); });
}

// Forgets that the reader acted (the tests of this file, which share one page).
export function forgetReader() {
  readerActed = false;
}

// Sets `view.style.height` to the fitting height now, when the window is resized and when the page above the view
// changes height (a notice, wrapped crumbs). `below` is the element after the view (or null). Returns {refit, stop}.
// MAP.350: with `options.fill` the view is 95% of the window's height (less what a held header covers), with the rest split above and below it, and the page is scrolled
// so it sits there. TEST.634: with `options.block` (an element above the view, or a function that gives it) the block from that element's top to the view's bottom is what
// fills the window: the view is that much shorter by the height of what lies above it in the block, and the page rests with the block's top (the row) at the buffer, so
// the row is not left under the held header. A block that is not shown (a `hidden` row has no height) is left out, and the view fills the window alone. The page is scrolled there once it has loaded and as what is above it settles, until the reader takes the page over: scrolls it, or presses a key, a mouse button or a finger on it (TEST.599: a
// Tab to the skip link at the top of the page was followed by a scroll to the map, which left the focused skip link above the window).
export function watchWindowFit(view, below, options) {
  // `busy` keeps a refit from starting another (the height it sets wakes the observer). `readerScrolled` says the reader scrolled
  // the page; `ourScroll` marks a scroll this code made, so that it is not taken for the reader's.
  let busy = false;
  const fill = !!(options && options.fill);
  let readerScrolled = false;
  let ourScroll = false;
  // The height of the header the page holds at the top of the window (position fixed or sticky), which the map is not to go under.
  function covered() {
    const header = document.querySelector("header");
    if (!header) return 0;
    const position = window.getComputedStyle(header).position;
    return position === "fixed" || position === "sticky" ? Math.round(header.getBoundingClientRect().bottom) : 0;
  }
  // The block's top row, as a rectangle, or null when there is none or it is not shown.
  function blockRect() {
    const element = options && (typeof options.block === "function" ? options.block() : options.block);
    if (!element || !element.getBoundingClientRect) return null;
    const rect = element.getBoundingClientRect();
    return rect.height > 0 ? rect : null;
  }
  // How far the view's top lies below the block's top: the height of the row and what is between it and the view.
  function above() {
    const row = blockRect();
    return row ? Math.max(0, view.getBoundingClientRect().top - row.top) : 0;
  }
  // Scrolls the page so that the view (or its block) sits in the middle of what the header leaves of the window. Only for a view
  // that fills the window, and never once the reader has taken the page over.
  function align() {
    if (!fill || readerScrolled || readerActed) return;
    const doc = document.documentElement;
    const rect = view.getBoundingClientRect();
    const row = blockRect();
    const start = row ? Math.min(row.top, rect.top) : rect.top;
    const hidden = covered();
    const buffer = fillBuffer(window.innerHeight, rect.bottom - start, hidden);
    const to = alignScroll(start + (window.scrollY || 0), window.scrollY || 0, Math.max(0, doc.scrollHeight - window.innerHeight), Object.assign({}, options, { covered: hidden, buffer: buffer }));
    if (to === null) return;
    ourScroll = true;
    window.scrollTo(0, to);
    window.requestAnimationFrame(function () { ourScroll = false; });
  }
  // Sets the view's height to what fits now, then aligns the page.
  function refit() {
    if (busy) return;
    busy = true;
    try {
      const rect = view.getBoundingClientRect();
      const top = rect.top + (window.scrollY || 0);
      const under = below ? below.getBoundingClientRect().height : 0;
      const height = fill ? fillHeight(window.innerHeight, Object.assign({}, options, { covered: covered(), above: above() })) : fitHeight(window.innerHeight, top, under, options);
      const wanted = height + "px";
      if (view.style.height !== wanted) view.style.height = wanted;
      align();
    } finally {
      busy = false;
    }
  }
  // A scroll that is not ours is the reader's.
  function onScroll() {
    if (!ourScroll) readerScrolled = true;
  }
  if (fill) window.addEventListener("scroll", onScroll, { passive: true });
  if (fill) window.addEventListener("load", refit);
  let observer = null;
  const page = view.closest ? view.closest("main, .app-main") : null;
  if (typeof ResizeObserver !== "undefined") {
    observer = new ResizeObserver(refit);
    if (page) observer.observe(page);
    if (below) observer.observe(below);
    const row = options && (typeof options.block === "function" ? options.block() : options.block);
    if (row && row.getBoundingClientRect) observer.observe(row);
    if (fill && document.querySelector("header")) observer.observe(document.querySelector("header"));
  }
  window.addEventListener("resize", refit);
  refit();
  return {
    refit: refit,
    // Stops watching: the observer and the window's listeners.
    stop: function () {
      if (observer) observer.disconnect();
      window.removeEventListener("resize", refit);
      window.removeEventListener("scroll", onScroll);
      window.removeEventListener("load", refit);
    },
  };
}

// UX.142: the widest a box of fixed shape (a nav chart, the system diagram: `aspect` is width over height) may be so that its height stays
// within what the window leaves it (`fillHeight`), in pixels; the box takes the width of its column when that is less.
export function fitWidth(windowHeight, aspect, options) {
  if (!Number.isFinite(aspect) || aspect <= 0) return Infinity;
  return Math.max(1, Math.round(fillHeight(windowHeight, options) * aspect));
}

// Keeps a box of fixed shape inside the window: sets `view.style.maxWidth` to `fitWidth` now, when the window is resized, when the header
// above it changes height and when the box itself is shown (a diagram hidden behind a switch). The CSS keeps its `aspect-ratio`, so its
// height follows. Returns {refit, stop}.
export function watchWindowBox(view, aspect, options) {
  let busy = false;
  // The height of a header held at the top of the window, as in `watchWindowFit`.
  function covered() {
    const header = document.querySelector("header");
    if (!header) return 0;
    const position = window.getComputedStyle(header).position;
    return position === "fixed" || position === "sticky" ? Math.round(header.getBoundingClientRect().bottom) : 0;
  }
  // Sets the box's greatest width to what fits now.
  function refit() {
    if (busy) return;
    busy = true;
    try {
      const wanted = fitWidth(window.innerHeight, aspect, Object.assign({}, options, { covered: covered() })) + "px";
      if (view.style.maxWidth !== wanted) view.style.maxWidth = wanted;
    } finally {
      busy = false;
    }
  }
  let observer = null;
  if (typeof ResizeObserver !== "undefined") {
    observer = new ResizeObserver(refit);
    observer.observe(view);
    if (document.querySelector("header")) observer.observe(document.querySelector("header"));
  }
  window.addEventListener("resize", refit);
  refit();
  return {
    refit: refit,
    stop: function () {
      if (observer) observer.disconnect();
      window.removeEventListener("resize", refit);
    },
  };
}
