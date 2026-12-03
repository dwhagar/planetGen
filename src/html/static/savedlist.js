// html/static/savedlist.js
//
// The saved-list store (UX.129): one list of saved entries of one kind (bookmarks now, saved courses for NAV.18),
// behind a backend that may answer later than it is asked. The page scripts that show a list (bookmarks.js) sit on
// top of this and know nothing of where the list is kept.
//
// A backend is {available(), load(), save(entries), subscribe(fn)}:
// - available(): false when nothing can be saved here (storage blocked, no database named); then load() gives [].
// - load(): the stored entries, or a promise of them.
// - save(entries): true when the whole list was kept, or a promise of that.
// - subscribe(fn): calls fn() whenever the stored list may have changed somewhere else (another tab, another copy of
//   the script on the page); the store reads it again.
// `localBackend` is the browser's own localStorage, one key per database, the format the bookmarks have always had
// (a JSON array of entries). An account backend (USR.7, NAV.19) is another object of the same shape.
//
// A store is made from a backend and what makes an entry of this kind:
// - keyOf(entry): the string an entry is known by, or null when it is not an entry of this kind;
// - build(entry): the form that is saved (default: the entry as given);
// - max: the most entries there can be;
// - words: {invalid, full, blocked, duplicate}, the reasons `add` and `replace` give (full may be a function of max);
// - stamp: a function giving what to record with every new entry (the galaxy instance stamp UX.46 needs, as
//   `entry.stamp`), or nothing.
//
// Reads (`list`, `find`) answer at once from what was last loaded; `ready` settles when the first load has. Writes
// (`add`, `rename`, `remove`, `move`, `replace`, `setAll`) read the stored list again first, so a change made elsewhere is never overwritten, then
// save, and answer when the backend has. `onChange` is called after every change, here or elsewhere.

// The event a save fires on `window`, so that another copy of the script on the same page reads the list again. (Another tab
// hears of it through the browser's own `storage` event.)
export const CHANGE_EVENT = "planetgen-saved-change";

// The list kept in `localStorage` under `prefix + suffix()` (suffix() is "" when no database is named: then
// nothing is kept). `storage()` gives the Storage object, and throws or gives null where there is none.
export function localBackend({ prefix, suffix, storage }) {
  const getStorage = storage || function () { return window.localStorage; };

  function key() {
    const name = suffix();
    return name ? prefix + name : null;
  }

  return {
    available: function () { return key() !== null; },
    // The stored array; an empty one when no database is named, nothing is stored, or what is stored does not read as an array.
    load: function () {
      const k = key();
      if (!k) return [];
      try {
        const parsed = JSON.parse(getStorage().getItem(k) || "[]");
        return Array.isArray(parsed) ? parsed : [];
      } catch (e) {
        return [];
      }
    },
    // Stores the whole list and fires `CHANGE_EVENT`. False when no database is named or the browser refuses the write.
    save: function (entries) {
      const k = key();
      if (!k) return false;
      try {
        getStorage().setItem(k, JSON.stringify(entries));
      } catch (e) {
        return false;
      }
      window.dispatchEvent(new CustomEvent(CHANGE_EVENT, { detail: { key: k } }));
      return true;
    },
    // Calls `fn` when this page saved the list (`CHANGE_EVENT`) or another tab changed it (`storage`, also when the whole storage
    // was cleared).
    subscribe: function (fn) {
      window.addEventListener(CHANGE_EVENT, function (event) {
        if (!event.detail || event.detail.key === key()) fn();
      });
      window.addEventListener("storage", function (event) {
        if (event.key === null || event.key === key()) fn();
      });
    },
  };
}

// Makes a store from a backend and from what makes an entry of its kind (each part is described at the top of the file).
// Returns `{ready, available, list, find, add, rename, remove, move, setAll, replace, onChange}`.
export function createStore({ backend, keyOf, build, max, words, stamp }) {
  const reasons = Object.assign({
    invalid: "That can't be saved.",
    full: function (most) { return "The list is full (" + most + " at most); delete one first."; },
    blocked: "This browser isn't letting the site save.",
    duplicate: "That is already in the list.",
  }, words || {});
  const listeners = [];
  let entries = [];
  let writes = Promise.resolve();

  // What the backend gave, as the store holds it: only what `keyOf` knows as an entry, and no more than `max`.
  function clean(raw) {
    return (Array.isArray(raw) ? raw : []).filter(function (entry) { return keyOf(entry) !== null; }).slice(0, max);
  }

  function notify() {
    listeners.slice().forEach(function (fn) { fn(); });
  }

  // Reads the stored list again. True when it differs from what was held.
  async function reload() {
    const next = clean(await backend.load());
    const changed = JSON.stringify(next) !== JSON.stringify(entries);
    entries = next;
    return changed;
  }

  // One write at a time, in the order asked.
  function enqueue(task) {
    const run = writes.then(task, task);
    writes = run.catch(function () {});
    return run;
  }

  function indexOf(list, key) {
    return list.findIndex(function (entry) { return keyOf(entry) === key; });
  }

  // Saves `next` as the whole list. When the backend kept it, the store holds it and the listeners are told. Resolves with
  // whether it was kept.
  async function keep(next) {
    if (!(await backend.save(next))) return false;
    entries = next;
    notify();
    return true;
  }

  const ready = reload();
  backend.subscribe(function () {
    reload().then(function (changed) { if (changed) notify(); });
  });

  return {
    ready: ready,
    available: function () { return backend.available(); },
    // Every entry, oldest first.
    list: function () { return entries.slice(); },
    // The entry known by `key`, or null.
    find: function (key) {
      const index = indexOf(entries, key);
      return index < 0 ? null : entries[index];
    },
    // Saves `entry`: {ok, entry} or {ok: false, reason}. Already saved is ok, as it was.
    add: function (entry) {
      return enqueue(async function () {
        const key = keyOf(entry);
        if (key === null) return { ok: false, reason: reasons.invalid };
        await reload();
        const index = indexOf(entries, key);
        if (index >= 0) return { ok: true, entry: entries[index] };
        if (entries.length >= max) {
          return { ok: false, reason: typeof reasons.full === "function" ? reasons.full(max) : reasons.full };
        }
        const saved = build ? build(entry) : Object.assign({}, entry);
        const mark = stamp ? stamp() : null;
        if (mark != null) saved.stamp = mark;
        if (!(await keep(entries.concat([saved])))) return { ok: false, reason: reasons.blocked };
        return { ok: true, entry: saved };
      });
    },
    // True when the entry known by `key` now has `name`.
    rename: function (key, name) {
      return enqueue(async function () {
        const trimmed = String(name).trim();
        await reload();
        const index = indexOf(entries, key);
        if (index < 0 || !trimmed) return false;
        const next = entries.slice();
        next[index] = Object.assign({}, next[index], { name: trimmed });
        return keep(next);
      });
    },
    // True when the entry known by `key` is gone.
    remove: function (key) {
      return enqueue(async function () {
        await reload();
        const index = indexOf(entries, key);
        if (index < 0) return false;
        return keep(entries.filter(function (_entry, n) { return n !== index; }));
      });
    },
    // True when the entry known by `key` has moved `by` places (negative: earlier) in the list, kept inside it.
    move: function (key, by) {
      return enqueue(async function () {
        await reload();
        const index = indexOf(entries, key);
        const to = Math.max(0, Math.min(entries.length - 1, index + by));
        if (index < 0 || to === index) return false;
        const next = entries.slice();
        const moved = next.splice(index, 1)[0];
        next.splice(to, 0, moved);
        return keep(next);
      });
    },
    // Makes the list exactly `given` (each made as `add` makes it; the ones that are not entries, or are repeated, are left out, and
    // no more than `max` are kept) in one write: {ok, count} or {ok: false, reason}.
    setAll: function (given) {
      return enqueue(async function () {
        const seen = {};
        const next = [];
        given.forEach(function (entry) {
          const key = keyOf(entry);
          if (key === null || seen[key] || next.length >= max) return;
          seen[key] = true;
          const saved = build ? build(entry) : Object.assign({}, entry);
          const mark = stamp ? stamp() : null;
          if (mark != null) saved.stamp = mark;
          next.push(saved);
        });
        if (!(await keep(next))) return { ok: false, reason: reasons.blocked };
        return { ok: true, count: next.length };
      });
    },
    // Puts `entry` (made as `add` makes it) in the place of the entry known by `key`: {ok, entry} or {ok: false, reason}. The new
    // entry may be known by another key, but not by one already in the list.
    replace: function (key, entry) {
      return enqueue(async function () {
        const newKey = keyOf(entry);
        if (newKey === null) return { ok: false, reason: reasons.invalid };
        await reload();
        const index = indexOf(entries, key);
        if (index < 0) return { ok: false, reason: reasons.invalid };
        const other = indexOf(entries, newKey);
        if (other >= 0 && other !== index) return { ok: false, reason: reasons.duplicate };
        const saved = build ? build(entry) : Object.assign({}, entry);
        const mark = stamp ? stamp() : null;
        if (mark != null) saved.stamp = mark;
        const next = entries.slice();
        next[index] = saved;
        if (!(await keep(next))) return { ok: false, reason: reasons.blocked };
        return { ok: true, entry: saved };
      });
    },
    // Calls `fn` after every change, here or elsewhere.
    onChange: function (fn) {
      listeners.push(fn);
    },
  };
}
