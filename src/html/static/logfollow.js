// html/static/logfollow.js
//
// Admin log boxes that follow the end of the log: a `<pre data-follow-end>` (the Update page's update.log, a queue
// run's log) is scrolled to its last line when the page loads and whenever its text changes. The reader who scrolls
// up pauses the following, so the lines they are reading stay put; scrolling back to the end, or pressing End, picks
// it up again. The Update page reloads itself while an update runs, so the pause (and the place read) is kept in
// sessionStorage across the reload. A separate file because the site's Content-Security-Policy allows no inline
// script. Without script the box shows the log from its top, as before.

// How close to the end of its text a box still counts as at the end, in pixels.
const NEAR_END_PX = 24;

// Whether the box is scrolled to its end, or within `NEAR_END_PX` of it.
function atEnd(pre) {
  return pre.scrollHeight - pre.scrollTop - pre.clientHeight < NEAR_END_PX;
}

// The sessionStorage key of a box: the page's path, then the box's id, or its number among the page's boxes when it has none.
function keyFor(pre, index) {
  return `logfollow:${location.pathname}:${pre.id || index}`;
}

// Keeps the place read (`value`, the box's `scrollTop`) for the next load of the page, or forgets it for `null`, which means
// the box follows the end.
function remember(key, value) {
  try {
    if (value === null) {
      sessionStorage.removeItem(key);
    } else {
      sessionStorage.setItem(key, String(value));
    }
  } catch (err) {
    // Storage blocked: the reload then follows the end, which is the default.
  }
}

// The place kept for a box, as a number; null when none is kept or the storage is blocked.
function recall(key) {
  try {
    const text = sessionStorage.getItem(key);
    return text === null ? null : Number(text);
  } catch (err) {
    return null;
  }
}

// Sets one box up: it goes to the place kept for it, or to the end when none is kept; the reader's scrolling then decides (at
// the end is following, anywhere else is a pause, and the place is kept); and while it follows it goes to the end again whenever
// its text changes. `data-following` on the box says which it is, "true" or "false".
function follow(pre, index) {
  const key = keyFor(pre, index);
  const saved = recall(key);
  let following = saved === null || Number.isNaN(saved);
  const toEnd = () => { pre.scrollTop = pre.scrollHeight; };
  if (following) {
    toEnd();
  } else {
    pre.scrollTop = saved;
  }
  pre.dataset.following = following ? "true" : "false";
  pre.addEventListener("scroll", () => {
    following = atEnd(pre);
    pre.dataset.following = following ? "true" : "false";
    remember(key, following ? null : pre.scrollTop);
  });
  new MutationObserver(() => {
    if (following) {
      toEnd();
    }
  }).observe(pre, { childList: true, characterData: true, subtree: true });
  // Fonts and the layout settle after load and can lengthen the box.
  window.addEventListener("load", () => {
    if (following) {
      toEnd();
    }
  });
}

// Every such box of the page.
document.querySelectorAll("pre[data-follow-end]").forEach(follow);
