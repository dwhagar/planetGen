// planetgen/console/static/console.js -- the engine console's page (OPS.437).
//
// It opens one EventSource on /engine/events (queue/eventstream.py): a `snapshot` first, then each `engine` event as it happens. The browser reconnects by itself and resends Last-Event-ID, so a dropped
// stream loses nothing; `resync` brings a new snapshot, and `down` (Redis does not answer) makes the page ask the ledger through /engine/api/work every few seconds until the stream comes back.
// Every text is set with textContent, never as HTML: a run's title is whatever a person typed.
(function () {
  "use strict";
  var LOG_LINES = 200;
  var stateLine = document.getElementById("state");
  var dutiesLine = document.getElementById("duties");
  var runList = document.getElementById("runs");
  var noRuns = document.getElementById("no-runs");
  var logList = document.getElementById("log");
  var runs = {};            // run id -> {title, kind, state, current, stages: [{name, units, done}]}
  var pollSeconds = parseInt(document.body.dataset.pollSeconds, 10) || 5;
  var poller = null;

  function clock(seconds) {
    return new Date(seconds * 1000).toLocaleTimeString();
  }

  function span(seconds) {
    seconds = Math.max(0, Math.round(seconds));
    var h = Math.floor(seconds / 3600), m = Math.floor((seconds % 3600) / 60), s = seconds % 60;
    return (h ? h + "h " : "") + (h || m ? m + "m " : "") + s + "s";
  }

  function showEngine(engine) {
    if (engine.alive) {
      stateLine.className = "up";
      stateLine.textContent = "The engine is running (since " + clock(engine.since) + ", up " + span(Date.now() / 1000 - engine.since) + ", " + engine.turns + " turns).";
    } else {
      stateLine.className = "down";
      stateLine.textContent = "The engine is not running. Runs wait in the queue until it starts again.";
    }
    var failing = engine.failing || [];
    dutiesLine.textContent = failing.length
      ? failing.map(function (f) { return f.duty + " has failed for " + f.turns + " turns: " + f.cause; }).join("; ")
      : "Every duty works.";
  }

  function button(label, runId, action) {
    var element = document.createElement("button");
    element.type = "button";
    element.textContent = label;
    element.addEventListener("click", function () {
      if (action === "cancel" && !window.confirm("Cancel this run? Its started units are stopped.")) { return; }
      element.disabled = true;
      fetch("/engine/api/work/" + encodeURIComponent(runId) + "/control", {
        method: "POST", credentials: "same-origin",
        headers: { "Content-Type": "application/json" }, body: JSON.stringify({ action: action })
      }).then(function (response) { return response.json(); }).then(function (body) {
        addLog(Date.now() / 1000, body.error ? "error" : "info", label + ": " + (body.error || (body.ok ? "done" : "nothing to do")));
      }).catch(function () { addLog(Date.now() / 1000, "error", label + ": the console could not be reached"); })
        .then(function () { element.disabled = false; });
    });
    return element;
  }

  function drawRun(runId) {
    var run = runs[runId];
    var item = runList.querySelector('[data-run="' + CSS.escape(runId) + '"]');
    if (!run) { if (item) { item.remove(); } return; }
    if (!item) {
      item = document.createElement("li");
      item.dataset.run = runId;
      runList.appendChild(item);
    }
    item.textContent = "";
    var title = document.createElement("div");
    title.className = "title";
    var link = document.createElement("a");
    link.href = "/admin/queue/" + encodeURIComponent(runId);
    link.textContent = run.title;
    title.appendChild(link);
    title.appendChild(document.createTextNode(" (" + run.kind + ", " + run.state + ")"));
    item.appendChild(title);
    run.stages.forEach(function (stage) {
      var row = document.createElement("div");
      row.className = "stage";
      var name = document.createElement("span");
      name.textContent = stage.label || "stage";
      var bar = document.createElement("progress");
      bar.max = Math.max(stage.units, 1);
      bar.value = Math.min(stage.done, bar.max);
      var count = document.createElement("span");
      count.textContent = stage.done + " of " + stage.units + " units";
      row.appendChild(name); row.appendChild(bar); row.appendChild(count);
      item.appendChild(row);
    });
    item.appendChild(button("Retry held", runId, "retry-held"));
    item.appendChild(button("Cancel", runId, "cancel"));
  }

  function drawRuns() {
    Array.prototype.slice.call(runList.children).forEach(function (item) {
      if (!runs[item.dataset.run]) { item.remove(); }
    });
    Object.keys(runs).forEach(drawRun);
    noRuns.hidden = Object.keys(runs).length > 0;
  }

  function addLog(seconds, level, text) {
    var line = document.createElement("li");
    line.className = level || "info";
    var time = document.createElement("time");
    time.textContent = clock(seconds);
    line.appendChild(time);
    line.appendChild(document.createTextNode(text));
    logList.insertBefore(line, logList.firstChild);
    while (logList.children.length > LOG_LINES) { logList.removeChild(logList.lastChild); }
  }

  function takeSnapshot(snapshot) {
    runs = {};
    snapshot.runs.forEach(function (run) { runs[run.id] = run; });
    showEngine(snapshot.engine);
    drawRuns();
  }

  function takeEvent(event) {
    var kind = event.kind || "";
    var text = (event.run ? event.run + ": " : "") + kind + (event.message ? " " + event.message : "");
    if (kind === "unit.done") {
      var run = runs[event.run];
      if (run) {
        var stage = run.stages[parseInt(event.stage, 10)];          // a unit.done event names its stage by its place in the run
        if (stage && event.done !== undefined) { stage.done = parseInt(event.done, 10) || stage.done; }
        drawRun(event.run);
      }
      return;          // a unit is not worth a line of its own: a galaxy makes thousands
    }
    addLog(parseFloat(event.t) || Date.now() / 1000, event.level, text);
    if (kind.indexOf("engine.") === 0 && kind !== "engine.failing" && kind !== "engine.works") { stateLine.className = "up"; }
    if (kind.indexOf("run.") === 0 && event.run && !runs[event.run]) { requestSnapshot(); }
  }

  var snapshotTimer = null;
  function requestSnapshot() {
    if (snapshotTimer) { return; }
    snapshotTimer = window.setTimeout(function () { snapshotTimer = null; source.close(); connect(); }, 1000);
  }

  function pollLedger() {
    fetch("/engine/api/work?limit=50", { credentials: "same-origin" }).then(function (response) { return response.json(); }).then(function (body) {
      if (!body.available) { return; }
      runs = {};
      (body.items || []).forEach(function (item) {
        if (item.live) {
          runs[item.id] = { title: item.title, kind: item.kind, state: item.state, stages: [{ label: item.stage ? item.stage.label : "units", units: item.units, done: item.units_done }] };
        }
      });
      drawRuns();
    }).catch(function () { /* the next poll tries again */ });
  }

  var source = null;
  function connect() {
    source = new EventSource("/engine/events");
    source.addEventListener("snapshot", function (e) { stopPolling(); takeSnapshot(JSON.parse(e.data)); });
    source.addEventListener("engine", function (e) { takeEvent(JSON.parse(e.data)); });
    source.addEventListener("resync", function (e) { addLog(Date.now() / 1000, "warning", JSON.parse(e.data).reason); });
    source.addEventListener("down", function (e) {
      var data = JSON.parse(e.data);
      stateLine.className = "down";
      stateLine.textContent = "Redis does not answer: the page asks the ledger every " + (data.poll_seconds || pollSeconds) + " seconds until it does.";
      startPolling(data.poll_seconds || pollSeconds);
    });
    source.onerror = function () {
      if (source.readyState === EventSource.CLOSED) {
        stateLine.className = "down";
        stateLine.textContent = "The console stream was refused: sign in again, then reload.";
      }
    };
  }

  function startPolling(seconds) {
    if (poller === null) { pollLedger(); poller = window.setInterval(pollLedger, seconds * 1000); }
  }

  function stopPolling() {
    if (poller !== null) { window.clearInterval(poller); poller = null; }
  }

  connect();
})();
