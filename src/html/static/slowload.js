// static/slowload.js
//
// The loading state of a slow page (web/lib/slowroute.py, UX.118). The server answers a page whose data is being
// built by a queued job (PERF.105) with the page's frame and a progress bar; this polls the job
// (`GET /api/page-jobs/<id>`), draws its estimated progress, and when the job has succeeded fetches the same address
// again and swaps the finished content in without reloading the page. If that page is waiting for another job (a
// search asks for several answers) it carries on with that one. A failed or canceled job shows its reason and a
// Try again (the fetch carries `X-Slow-Retry`, so a new job replaces the failed one). Stop waiting only stops this
// page polling: the job is shared by every visitor who asked for the same thing, so it goes on, and Check again
// picks it up. Without JavaScript the page refreshes itself (a `<noscript>` meta refresh).
//
// The progress is an estimate, not a count (the answer is one query), and the text says so.

// This module's own `?v=` query, so that what it imports is loaded at the same version.
const VERSION_QUERY = new URL(import.meta.url).search;
// The formatters load by the script's own version (a static import cannot carry it). The buttons are wired at once
// and the polling starts when they have arrived: a top-level `await` here left Stop waiting on the screen, clicked
// and doing nothing, until both had loaded (TEST.248).
let formatNumber = null;
let formatDurationSeconds = null;
const formatters = Promise.all([
  import(`./numberformat.js${VERSION_QUERY}`),
  import(`./unitladder.js${VERSION_QUERY}`),
]).then(function ([numbers, ladder]) {
  formatNumber = numbers.formatNumber;
  formatDurationSeconds = ladder.formatDurationSeconds;
});

// How long between two asks about the job, in milliseconds.
const POLL_MS = 1000;
// The request header that has the server replace a failed job with a new one (Try again).
const RETRY_HEADER = "X-Slow-Retry";
// What the status line says for each state of the job when there is no progress to give.
const STATE_TEXT = {
  queued: "Waiting for a worker to start building this page.",
  running: "Building this page.",
  failed: "This page could not be built.",
  canceled: "An administrator stopped building this page.",
  succeeded: "Built. Showing it now.",
};

// The loading panel, or null on a page that is not waiting. `timer` is the next poll, `stopped` is true after Stop waiting or a
// failure, and `busy` is true while a poll or a fetch of the page is out.
let panel = document.querySelector("[data-slow-load]");
let timer = null;
let stopped = false;
let busy = false;

// The panel's element `data-slow-<name>`, or null.
function part(name) {
  return panel.querySelector(`[data-slow-${name}]`);
}

// Writes `text` in that part, when it is there and does not read so already.
function setText(name, text) {
  const el = part(name);
  if (el && el.textContent !== text) el.textContent = text;
}

// Shows or hides that part, when it is there.
function show(name, visible) {
  const el = part(name);
  if (el) el.hidden = !visible;
}

// The bar's value, 0 to 100, or null when it can't say (queued, or the size is not known).
function percentOf(job) {
  if (job.state === "succeeded") return 100;
  if (job.state !== "running" || !job.total || job.done == null) return null;
  return Math.min(99, Math.floor((100 * job.done) / job.total));
}

// The status line of a job: its estimated progress and the time left while it runs and its size is known, else the plain text
// of its state.
function statusText(job) {
  const percent = percentOf(job);
  if (job.state !== "running" || percent === null) return STATE_TEXT[job.state] || "";
  const left = job.eta_seconds == null ? "still working" : `about ${formatDurationSeconds(job.eta_seconds)} left`;
  return `About ${percent}% (an estimate: ${formatNumber(job.done)} of ${formatNumber(job.total)} rows), ${left}.`;
}

// Draws a job's state: the bar (left without a value, which a browser draws as busy, when the progress cannot be told), the
// percentage, the status line, the reason of a failed or canceled job, and the buttons (Stop waiting while the job goes, Try
// again after a failure).
function render(job) {
  panel.dataset.state = job.state;
  const bar = part("bar");
  const percent = percentOf(job);
  if (bar) {
    if (percent === null) bar.removeAttribute("value"); // indeterminate
    else bar.value = percent;
  }
  setText("percent", percent === null ? "" : `${percent}%`);
  const failed = job.state === "failed" || job.state === "canceled";
  setText("status", failed ? "" : statusText(job));
  const error = part("error");
  if (error) {
    error.textContent = failed ? (job.state === "failed" ? job.error || STATE_TEXT.failed : STATE_TEXT.canceled) : "";
    error.hidden = !failed;
  }
  show("stop", !failed && !stopped);
  show("retry", failed);
}

// Arms the next poll, unless the visitor stopped waiting.
function schedule() {
  window.clearTimeout(timer);
  if (!stopped) timer = window.setTimeout(poll, POLL_MS);
}

// One ask about the job. It draws the state, then brings the page in when the job has succeeded or is gone (a 404), stops on a
// failed or canceled job, and otherwise arms the next ask. An answer that arrives after Stop waiting is dropped. When the server
// cannot be reached the status line says so and the next ask is armed all the same.
async function poll() {
  if (stopped || busy) return;
  busy = true;
  try {
    const response = await fetch(panel.dataset.statusUrl, { cache: "no-store", headers: { Accept: "application/json" } });
    if (stopped) {
      busy = false; // "Stop waiting" was pressed while this answer was on its way: it must not undo the stop
      return;
    }
    if (response.status === 404) {
      busy = false;
      await bring(false); // the job is gone (finished long ago, or expired): ask for the page itself
      return;
    }
    if (!response.ok) throw new Error(`HTTP ${response.status}`);
    const job = await response.json();
    if (stopped) {
      busy = false;
      return;
    }
    render(job);
    if (job.state === "succeeded") {
      busy = false;
      await bring(false);
      return;
    }
    if (job.state === "failed" || job.state === "canceled") {
      busy = false;
      return;
    }
    setText("status", statusText(job));
  } catch (error) {
    setText("status", "Can't reach the server; trying again.");
  }
  busy = false;
  schedule();
}

// Fetches the page at this address and puts what it answers in place: the finished content, or, when it is
// waiting for another job, that job's progress.
async function bring(retry) {
  busy = true;
  try {
    const headers = { Accept: "text/html" };
    if (retry) headers[RETRY_HEADER] = "1";
    const response = await fetch(window.location.href, { cache: "no-store", headers });
    const text = await response.text();
    if (response.status !== 200 && response.status !== 202) {
      fail(`The page could not be built (HTTP ${response.status}).`);
      return;
    }
    const next = new DOMParser().parseFromString(text, "text/html");
    const waiting = next.querySelector("[data-slow-load]");
    if (response.status === 202 && waiting) {
      panel.dataset.job = waiting.dataset.job;
      panel.dataset.statusUrl = waiting.dataset.statusUrl;
      busy = false;
      stopped = false;
      await poll();
      return;
    }
    swapIn(next);
  } catch (error) {
    fail("Can't reach the server.");
  }
  busy = false;
}

// Ends the waiting with `message` as the reason: no more polls, and only Try again is offered.
function fail(message) {
  stopped = true;
  window.clearTimeout(timer);
  panel.dataset.state = "failed";
  setText("status", "");
  const error = part("error");
  if (error) {
    error.textContent = message;
    error.hidden = false;
  }
  show("stop", false);
  show("resume", false);
  show("retry", true);
}

// Puts the finished page `next` (a parsed document) in place: its title, the module scripts this page lacks, and the children of
// its `<main>`, which then takes the focus. When either document has no `<main>` the whole page is reloaded instead.
function swapIn(next) {
  const main = document.getElementById("main");
  const fresh = next.getElementById("main");
  if (!main || !fresh) {
    window.location.reload();
    return;
  }
  document.title = next.title || document.title;
  // The finished page's own scripts (its table, say) run once, when they load: bring in the ones this page lacks.
  const have = new Set(Array.from(document.querySelectorAll("script[src]")).map((el) => el.getAttribute("src")));
  for (const script of next.querySelectorAll("script[type=module][src]")) {
    const src = script.getAttribute("src");
    if (have.has(src)) continue;
    const copy = document.createElement("script");
    copy.type = "module";
    copy.src = src;
    document.head.appendChild(copy);
  }
  main.replaceChildren(...Array.from(fresh.childNodes));
  main.focus();
}

// Stop waiting: this page polls no more, and Check again is offered.
function stop() {
  stopped = true;
  window.clearTimeout(timer);
  setText("status", "Stopped waiting. The page is still being built for anyone else who asked; check again when you like.");
  show("stop", false);
  show("resume", true);
}

// Check again: polls once more, as soon as the formatters are in.
function resume() {
  stopped = false;
  show("resume", false);
  show("stop", true);
  formatters.then(poll);
}

// The three buttons are wired at once. The polling starts when the formatters are in, unless the page arrived with a job that
// had already failed or been canceled.
if (panel) {
  panel.querySelector("[data-slow-stop]")?.addEventListener("click", stop);
  panel.querySelector("[data-slow-resume]")?.addEventListener("click", resume);
  panel.querySelector("[data-slow-retry]")?.addEventListener("click", () => {
    stopped = false;
    show("retry", false);
    setText("status", STATE_TEXT.queued);
    formatters.then(function () { bring(true); });
  });
  const failedAtStart = panel.dataset.state === "failed" || panel.dataset.state === "canceled";
  if (!failedAtStart) formatters.then(schedule);
}
