// static/adminjobstrip.js
//
// The job strip on every admin page (partials/admin_jobstrip.html, ADM.119, ADM.123, PERF.154): the running job with its
// stage, bar, elapsed time and a Cancel button, and under it the waiting list in the order it arrived: each waiting job
// with Discard (and Start now once the job before it failed), each waiting run with its place. Kept current from `/admin/generate/status` (the `strip` field). It polls every few seconds
// while a job runs or waits, once a minute when none does, and not at all while the tab is hidden or the admin is logged out. When the job ends the strip says so and links to the
// job; the next page load hides it. Without script the strip is the jobs as of the page load.

// How long between two asks while a job runs or waits, in milliseconds.
export const POLL_MS = 3000;
// PERF.263: with nothing running or waiting the strip asks this rarely (each ask looks the admin up, `/api/auth/me`), and the tab asks again at once when it is shown or focused.
export const IDLE_POLL_MS = 60000;

// How long to wait before the next ask: quick while a job runs or waits, slow when nothing does.
export function delayFor(busy) {
  return busy ? POLL_MS : IDLE_POLL_MS;
}

// A button that posts `action` for the waiting entry `ticket` to the strip's form address.
function form(parts, action, ticket, label) {
  const element = document.createElement("form");
  element.setAttribute("method", "post");
  element.setAttribute("action", parts.root.dataset.actionUrl);
  element.setAttribute("class", "admin-jobstrip-form");
  for (const [name, value] of [[parts.root.dataset.csrfField, parts.root.dataset.csrfToken], ["action", action], ["ticket", ticket]]) {
    const input = document.createElement("input");
    input.setAttribute("type", "hidden");
    input.setAttribute("name", name);
    input.setAttribute("value", value);
    element.appendChild(input);
  }
  const button = document.createElement("button");
  button.setAttribute("type", "submit");
  button.textContent = label;
  element.appendChild(button);
  return element;
}

// One waiting entry of the list: its title, what it waits for, and its buttons.
function entryItem(parts, entry) {
  const item = document.createElement("li");
  const title = document.createElement("strong");
  title.textContent = entry.title;
  const note = document.createElement("span");
  note.setAttribute("class", "admin-jobstrip-text");
  note.textContent = entry.note;
  item.appendChild(title);
  item.appendChild(note);
  if (entry.startable) item.appendChild(form(parts, "start_queued", entry.ticket, "Start now"));
  if (entry.discardable) item.appendChild(form(parts, "discard_queued", entry.ticket, "Discard"));
  return item;
}

// Fill the strip's parts from the status JSON's `strip` (`{job, line}`, or `null` when nothing runs or waits).
// `previous` is the job shown last time; returns the job shown now.
export function apply(strip, parts, previous) {
  const job = strip ? strip.job : null;
  const line = strip && strip.line ? strip.line : [];
  const queued = line.length > 0;
  parts.queued.hidden = !queued;
  parts.line.replaceChildren(...line.map((entry) => entryItem(parts, entry)));
  if (job) {
    parts.run.hidden = false;
    parts.title.textContent = job.title;
    parts.title.setAttribute("href", job.url);
    parts.text.textContent = job.text;
    parts.elapsed.textContent = job.elapsed_text;
    parts.jobId.value = job.id;
    parts.cancel.hidden = false;
    parts.bar.hidden = false;
    if (job.value === null || job.value === undefined) parts.bar.removeAttribute("value");
    else parts.bar.value = job.value;
    parts.root.hidden = false;
    return job;
  }
  if (previous) {
    parts.text.textContent = "Finished.";
    parts.bar.hidden = true;
    parts.cancel.hidden = true;
    parts.run.hidden = false;
    parts.root.hidden = false;
  } else {
    parts.run.hidden = true;
    parts.root.hidden = !queued;
  }
  return null;
}

// Wires the strip `root` (`[data-job-strip]`): finds its parts (the `data-strip-*` elements), keeps them current from
// `root.dataset.statusUrl` on the delays of `delayFor`, stops asking while the tab is hidden, asks at once when the tab is
// shown or focused, and has Cancel ask "are you sure" before its form is sent.
export function init(root) {
  const find = (name) => root.querySelector(`[data-strip-${name}]`);
  const parts = {
    root, run: find("run"), title: find("title"), text: find("text"), bar: find("bar"), elapsed: find("elapsed"),
    cancel: find("cancel"), jobId: find("job"), queued: find("queued"), line: find("line"),
  };
  // The job the page was loaded with (only its id is known yet), or none: `apply` needs it to tell "finished" from "never ran".
  let previous = parts.run.hidden ? null : { id: parts.jobId.value };
  let timer = null;

  // One ask: reads the status, shows its `strip` and arms the next ask. A 401 or 403 means the admin is logged out, and the
  // asking ends there; any other failure is tried again on the usual delay.
  async function poll() {
    timer = null;
    try {
      const response = await fetch(root.dataset.statusUrl, { credentials: "same-origin", headers: { Accept: "application/json" } });
      if (response.ok) previous = apply((await response.json()).strip, parts, previous);
      else if (response.status === 401 || response.status === 403) return;      // logged out: nothing to keep current
    } catch {
      // a dropped connection: try again at the next tick
    }
    schedule();
  }

  // Arms the next ask, unless one is armed already or the tab is hidden. Busy (the short delay) is a job shown or a waiting list shown.
  function schedule() {
    const busy = previous !== null || !parts.queued.hidden;
    if (timer === null && !document.hidden) timer = setTimeout(poll, delayFor(busy));
  }

  document.addEventListener("visibilitychange", () => {
    if (document.hidden) { clearTimeout(timer); timer = null; } else poll();
  });
  window.addEventListener("focus", () => { if (!document.hidden) { clearTimeout(timer); timer = null; poll(); } });
  parts.cancel.addEventListener("submit", (event) => {
    if (!window.confirm(`Cancel "${parts.title.textContent}"?`)) event.preventDefault();
  });
  schedule();
}

// Starts the strip of the page this is loaded on. A test that imports the file outside a page has no `document`, and nothing starts.
if (typeof document !== "undefined") {
  const root = document.querySelector("[data-job-strip]");
  if (root) init(root);
}
