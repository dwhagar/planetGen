// html/static/systemnav.js
//
// The NAV buttons of a body's info panel on the System Map, in both views
// (NAV.50). The server gives the System Map's root element URL templates
// (`planetgen/web/system_pages.py` `body_nav`), each with `{ref}` where the
// body's object reference goes (`star:0008000000-4000000-001`, `planet:0008000000-4000000-002`, ...):
// - data-nav-start, data-nav-end: "Start Here" and "End Here", which open
//   the NAV page with that end chosen;
// - data-nav-take and data-nav-label: while a start or destination is
//   being picked (`?pick=...`), the one button that returns to the NAV page
//   with the course;
// - data-nav-view, with no pick: the View button to the body's own page (UX.143, MAP.254);
// - data-nav-nearby, with no pick: "What's within N pc" (NAV.45), the What's
//   nearby page with the body filled in (`data-nav-nearby-label` is the link's words).

// The printed object ID (API.23: `0008000000-4000000-00D`), as `objectref.js` parses it; a plain number matches too.
const REF = /^(star|planet|moon|belt|comet):[0-9A-Fa-f]+(-[0-9A-Fa-f]+){0,2}$/;

// The URL of a template for a body: `{ref}` replaced by the reference, percent-encoded with its colon kept readable.
function fill(template, ref) {
  return template.replace("{ref}", encodeURIComponent(ref).replace(/%3A/gi, ":"));
}

// The buttons for the body `ref` as [{label, href, primary}], read from
// `root`'s data attributes; none for anything that is not a body.
export function navActions(root, ref) {
  if (!root || !REF.test(String(ref || ""))) return [];
  const data = root.dataset;
  if (data.navTake) return [{ label: data.navLabel || "Use This", href: fill(data.navTake, ref), primary: true }];
  const actions = [];
  if (data.navStart) actions.push({ label: "Start Here", href: fill(data.navStart, ref) });
  if (data.navEnd) actions.push({ label: "End Here", href: fill(data.navEnd, ref) });
  return actions;
}

// The "What's within N pc" link for the body `ref` as [{label, href}], none while a
// course is being picked or for anything that is not a body.
export function nearbyLinks(root, ref) {
  if (!root || !REF.test(String(ref || ""))) return [];
  const data = root.dataset;
  if (!data.navNearby || data.navTake) return [];
  return [{ label: data.navNearbyLabel || "What’s nearby", href: fill(data.navNearby, ref) }];
}

// The View button for the body `ref` ({label, href}), or null while a course is being picked or for anything
// that is not a body. `kind` words the label ("View planet →").
export function viewLink(root, ref, kind) {
  if (!root || !REF.test(String(ref || ""))) return null;
  const data = root.dataset;
  if (!data.navView || data.navTake) return null;
  return { label: "View " + (kind || "body") + " →", href: fill(data.navView, ref) };
}
