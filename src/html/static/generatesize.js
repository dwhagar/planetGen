// static/generatesize.js
//
// The live "how big" line under a Generate form (ADM.126): the fields of the form go to the server a moment after the
// last change, and the line shows how many sectors, star systems and stars the run would make, what it adds to the
// database and how long it takes, or why the values cannot be sized yet. The server answers with the estimate the
// Review step shows (`planetgen galaxy --estimate-only`, cached by the form's values); nothing is started or written.
// A big galaxy takes minutes: the server then answers "working" at once and the line asks again every few seconds.

// How long after the last change the form's values are sent, in milliseconds.
const WAIT_MS = 400;
// What the line starts with when the values cannot be sized; the server's reason follows.
const NOT_SIZED = "Not sized yet: ";
// What the line says while the server works the estimate out, when its answer brings no words of its own.
const WORKING = "Working out how big this would be. ";
// How long until the next ask while the server is working, when its answer names no `retry_seconds`, in milliseconds.
const RETRY_MS = 3000;
// How many answers of "working" in a row the line asks again after.
const MAX_RETRIES = 400;   // the server works the estimate out in the work queue (ADM.141); about twenty minutes

// Writes `text` in the line, with the class `error` when `isError`, and hides the line when the text is empty.
function show(note, text, isError) {
  note.textContent = text;
  note.classList.toggle("error", Boolean(isError));
  note.hidden = !text;
}

// Shows the server's answer by its `state`: `ready` is the estimate's line (with the refusal after it, as an error, when the run
// would be refused), `working` the server's message or `WORKING`, `invalid` the reason after `NOT_SIZED`. Any other state
// empties the line.
function draw(note, answer) {
  if (answer.state === "ready") {
    show(note, answer.refused && answer.refusal ? `${answer.line} ${answer.refusal}` : answer.line, answer.refused);
  } else if (answer.state === "working") {
    show(note, answer.message || WORKING, false);
  } else if (answer.state === "invalid") {
    show(note, NOT_SIZED + answer.message, false);
  } else {
    show(note, "", false);
  }
}

// Imported with this module's own `?v=` query, as systemmap.js explains.
const VERSION_QUERY = new URL(import.meta.url).search;
const { fieldsReady } = await import(`./fieldsready.js${VERSION_QUERY}`);
await fieldsReady();

// Each size line (`data-size-report`) sizes the form it sits in, from the address in its `data-url`.
for (const note of document.querySelectorAll("[data-size-report]")) {
  const form = note.closest("form");
  let timer = null;
  let sent = 0;
  let pending = null;
  let retries = 0;
  // Sends the form's fields (all but the CSRF token and any file) and shows the answer. Only the newest ask counts: an older
  // request still out is aborted, and an answer that comes back after a newer ask went out is dropped. The line is `aria-busy`
  // while the newest ask is out. A failed ask empties the line.
  const ask = async () => {
    const query = new URLSearchParams();
    for (const [name, value] of new FormData(form)) {
      if (name !== "csrf_token" && typeof value === "string") query.append(name, value);
    }
    const mine = ++sent;
    if (pending) pending.abort();
    pending = new AbortController();
    note.setAttribute("aria-busy", "true");
    try {
      const response = await fetch(`${note.dataset.url}?${query}`, {
        credentials: "same-origin", headers: { Accept: "application/json" }, signal: pending.signal,
      });
      const answer = response.ok ? await response.json() : { state: "none" };
      if (mine === sent) {
        draw(note, answer);
        // The estimate is being worked out in the background: ask again until it is there.
        if (answer.state === "working" && retries++ < MAX_RETRIES) {
          clearTimeout(timer);
          timer = setTimeout(ask, (Number(answer.retry_seconds) || RETRY_MS / 1000) * 1000);
        } else {
          retries = 0;
        }
      }
    } catch (error) {
      if (mine === sent && error.name !== "AbortError") show(note, "", false);
    } finally {
      if (mine === sent) note.removeAttribute("aria-busy");
    }
  };
  // A change of the form: ask once the typing pauses, with the count of "working" answers started anew.
  const later = () => { clearTimeout(timer); retries = 0; timer = setTimeout(ask, WAIT_MS); };
  form.addEventListener("input", later);
  form.addEventListener("change", later);
  form.addEventListener("sl-change", later);
  note.hidden = true;
  ask();
}
