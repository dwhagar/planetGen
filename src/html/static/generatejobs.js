// static/generatejobs.js
//
// Keeps the admin Generate page's "Current job" panel live
// (web/templates/generate.html and generate_job.html) from the job's
// Server-Sent Events stream (ADM.22, `/admin/generate/jobs/<id>/stream`):
// `state` events redraw the step, progress bar, elapsed time and error in
// place, `log` events feed the output terminal (static/joblog.js), and
// `done` ends it. The stream closes itself every so often (a request must
// stay under Apache's request timeout); the browser reconnects with the
// byte offset it reached, so no output is lost or repeated. When the job
// finishes, the Generate page reloads itself (unless it failed: the log then
// stays open until Continue is clicked) (so the galaxy summary, the
// job list and the forms catch up); a job's own page just stops.
// Without EventSource it polls /admin/generate/status instead, and
// without JavaScript the page still works: reload it to see progress.

// Imported with this module's own `?v=` query, as systemmap.js explains.
const VERSION_QUERY = new URL(import.meta.url).search;
const { createJobLog } = await import(`./joblog.js${VERSION_QUERY}`);
const { quietReconnect } = await import(`./connectionnote.js${VERSION_QUERY}`);

// How long between two asks of the polling fallback, in milliseconds; three times as long after an ask that failed.
const POLL_MS = 2000;
// How long the stream may stay down before the panel says the connection is lost, in milliseconds.
const RECONNECT_GRACE_MS = 8000;

// The Current job panel, or null on a page that shows no job.
const panel = document.getElementById("current-job");

// Writes `text` in the panel's element `selector`, when there is one and it does not read so already.
function setText(selector, text) {
  const el = panel.querySelector(selector);
  if (el && el.textContent !== text) el.textContent = text;
}

// Redraws the panel from a job's state (a `state` event, or the `job` of a poll): the title, the status badge, the step, the list
// of stages, the overall bar with its text and time left, the step's own bar (left without a value, which a browser draws as
// busy, while the step has no total and the job is not finished), the elapsed and remaining time, the error, and the link to the
// systems made so far. A finished job loses its Cancel button. Also keeps whether the job failed, for `finish`.
function render(job) {
  failed = job.status === "failed";
  setText("[data-job-title]", job.title || "Job");
  const status = panel.querySelector("[data-job-status]");
  if (status) {
    status.textContent = job.status;
    status.className = `badge job-${job.status}`;
  }
  setText("[data-job-step]", job.stage_text || (job.step_label ? `${job.step_marker}: ${job.step_label}` : ""));
  const stageList = panel.querySelector("[data-job-stages]");
  if (stageList && job.stage_list) {
    stageList.replaceChildren(...job.stage_list.map((stage) => {
      const item = document.createElement("li");
      item.className = `job-stage-${stage.state}`;
      item.append(`${stage.label} `);
      const note = document.createElement("span");
      note.className = "hint";
      note.textContent = stage.state + (stage.reason ? `: ${stage.reason}` : "");
      item.append(note);
      return item;
    }));
  }

  const overallRow = panel.querySelector("[data-job-overall-row]");
  if (overallRow) {
    overallRow.hidden = !job.overall_shown;
    const overall = overallRow.querySelector("[data-job-overall]");
    if (job.overall_value === null || job.overall_value === undefined) overall.removeAttribute("value");
    else overall.value = job.overall_value;
    setText("[data-job-overall-text]", job.overall_text || "");
    setText("[data-job-overall-remaining]", job.overall_remaining_label || "");
  }

  const bar = panel.querySelector("[data-job-progress]");
  if (bar) {
    if (job.progress_total) {
      bar.max = job.progress_total;
      bar.value = job.progress_completed || 0;
    } else if (job.finished) {
      bar.max = 1;
      bar.value = 1;
    } else {
      bar.removeAttribute("value"); // indeterminate
    }
  }
  setText("[data-job-progress-text]", job.progress_text || "");
  const detail = panel.querySelector("[data-job-progress-detail]");
  if (detail) {
    detail.textContent = job.progress_detail_text || "";
    detail.hidden = !job.progress_detail_text;
  }
  setText("[data-job-elapsed]", job.elapsed_text || "");
  setText("[data-job-remaining]", job.remaining_label || "");

  const error = panel.querySelector("[data-job-error]");
  if (error) {
    error.textContent = job.error || "";
    error.hidden = !job.error;
  }

  // ADM.151: the systems this run has made so far.
  const systems = panel.querySelector("[data-job-systems]");
  if (systems) {
    systems.hidden = !job.systems_url;
    if (job.systems_url) systems.href = job.systems_url;
  }

  if (job.finished) {
    const cancel = panel.querySelector("[data-job-cancel]");
    if (cancel) cancel.remove();
  }
}

// A job that succeeded or was canceled reloads the page (it is pinned to
// the job's own page, which just stops). One that failed stays as it is,
// with its error and log in view, until Continue is clicked (ADM.24).
function finish() {
  if ("jobPinned" in panel.dataset) return;
  if (failed) {
    const box = panel.querySelector("[data-job-continue]");
    const button = panel.querySelector("[data-job-continue-button]");
    if (box && button) {
      box.hidden = false;
      button.addEventListener("click", () => window.location.reload());
      button.focus();
      return;
    }
  }
  window.setTimeout(() => window.location.reload(), 1000);
}

// Whether the job's last state was `failed`: `render` sets it and `finish` reads it.
let failed = false;

// Copy log (ADM.25): the job's whole output, fetched from the download
// route, onto the clipboard, so an error trace can be pasted into a report.
function wireCopy(url) {
  const button = panel.querySelector("[data-job-copy]");
  const note = panel.querySelector("[data-job-copy-note]");
  if (!button || !navigator.clipboard) return;
  button.hidden = false;
  // Shows `text` in the note beside the button, or hides the note for an empty text.
  const say = (text) => {
    if (note) {
      note.textContent = text;
      note.hidden = !text;
    }
  };
  button.addEventListener("click", async () => {
    try {
      const response = await fetch(url, { credentials: "same-origin", cache: "no-store" });
      if (!response.ok) throw new Error(`status ${response.status}`);
      await navigator.clipboard.writeText(await response.text());
      say("Copied.");
    } catch (err) {
      say("Could not copy the log.");
    }
  });
}

// Shows `text` in the panel's connection note, or hides the note for an empty text.
function connection(text) {
  const note = panel.querySelector("[data-job-connection]");
  if (note) {
    note.textContent = text;
    note.hidden = !text;
  }
}

// Follows the job's event stream at `url`: a `log` event goes to the terminal `log`, a `state` event to `render`, and `done`
// closes the stream and finishes.
function stream(url, log) {
  const source = new EventSource(url, { withCredentials: true });
  source.addEventListener("log", (event) => log.write(JSON.parse(event.data).text));
  source.addEventListener("state", (event) => render(JSON.parse(event.data)));
  source.addEventListener("done", () => {
    source.close();
    connection("");
    finish();
  });
  // EventSource reconnects by itself, resuming from the last event id; the
  // server ends every response on purpose (STREAM_SECONDS), which the browser
  // reports as an error too, so the note waits to see whether it reconnects.
  const link = quietReconnect(connection, RECONNECT_GRACE_MS);
  source.addEventListener("open", () => link.restored());
  source.addEventListener("error", () => link.lost());
}

// The polling fallback: the job's state and the tail of its output.
async function poll(pre) {
  const url = new URL(panel.dataset.statusUrl, window.location.href);
  url.searchParams.set("job", panel.dataset.job);
  let body;
  try {
    const response = await fetch(url, { credentials: "same-origin", cache: "no-store" });
    if (!response.ok) throw new Error(`status ${response.status}`);
    body = await response.json();
  } catch (err) {
    window.setTimeout(() => poll(pre), POLL_MS * 3);
    return;
  }
  if (!body.job) return;
  render(body.job);
  if (pre && typeof body.log === "string" && pre.textContent !== body.log) {
    const atBottom = pre.scrollHeight - pre.scrollTop - pre.clientHeight < 24;
    pre.textContent = body.log;
    if (atBottom) pre.scrollTop = pre.scrollHeight;
  }
  if (!body.job.finished) {
    window.setTimeout(() => poll(pre), POLL_MS);
  } else {
    finish();
  }
}

// A panel that shows a job still going is kept live: by the stream when the browser has EventSource and the panel gives the
// address template (`data-job-url-template`, with `__JOB__` where the job's id goes), else by polling, with the log box first
// scrolled to its end.
if (panel && panel.dataset.job && !("jobFinished" in panel.dataset)) {
  const pre = panel.querySelector("[data-job-log]");
  if (typeof EventSource !== "undefined" && panel.dataset.jobUrlTemplate) {
    const base = panel.dataset.jobUrlTemplate.replace("__JOB__", encodeURIComponent(panel.dataset.job));
    wireCopy(`${base}/log`);
    stream(`${base}/stream`, await createJobLog(pre));
  } else {
    if (pre) pre.scrollTop = pre.scrollHeight;
    if (panel.dataset.jobUrlTemplate) {
      wireCopy(panel.dataset.jobUrlTemplate.replace("__JOB__", encodeURIComponent(panel.dataset.job)) + "/log");
    }
    window.setTimeout(() => poll(pre), POLL_MS);
  }
}
