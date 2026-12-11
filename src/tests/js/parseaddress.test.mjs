// tests/js/parseaddress.test.mjs -- static/galaxystages.js `parseAddress` (UX.334): what the address bar takes as a sector designation.

import { test } from "node:test";
import assert from "node:assert/strict";

import { installDom, STATIC_URL } from "./fakedom.mjs";

installDom("http://localhost/galaxy");
const S = await import(new URL("galaxystages.js", STATIC_URL).href);

test("a name or number of 7 to 9 hex characters is a name for the server, not a sector that cannot exist", () => {
  for (const text of ["Bead", "DECADE5", "1234567", "acceded", "deadbeef1"]) {
    assert.deepEqual(S.parseAddress(text, 10), { name: text }, text);
  }
});

test("a designation of 10 to 14 hex digits is read as one", () => {
  assert.deepEqual(S.parseAddress("1000000000", 10), { sector: { shell: 0, band: 0, wedge: 0 } });
  assert.ok(S.parseAddress("ffffffffffffff", 10).problem, "14 digits that are no cell are a problem, not a name");
});
