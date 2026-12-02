// html/static/tilepack.js
//
// MAP.159: reads the packed Galaxy Map nodes `/galaxy/nodes` sends and the
// node store keeps. planetgen/web/lib/tilepack.py writes them and describes
// the layout; this file is its reader, so the format has one definition on
// each side and a test (tests/test_tilepack.py with tests/js/tilepack.test.mjs)
// holds the two together.
//
// A response is "PGTB", the header's JSON length (u32), the header (stamp,
// generation, ..., `nodes`: [[key, byte length], ...]) and the nodes' bytes
// in that order. A node is "PGT1", the JSON length, its JSON (clouds, points,
// incomplete) and two star columns (`stars`, `generated`); a star's id is a
// whole number, a printed object ID or anything else JSON holds, whatever
// the list has (tilepack.py describes the three).

// The log10 ranges the codes run over: a star's luminosity (solar, 16 bits), temperature (K, 8 bits) and radius (solar, 8 bits).
// Code 0 is no value.
export const LUMINOSITY_LOG_RANGE = [-8, 8];
export const TEMPERATURE_LOG_RANGE = [2, 6];
export const RADIUS_LOG_RANGE = [-3, 4];

// The first four bytes of a node and of a response, and the largest 16-bit and 8-bit codes.
const MAGIC = "PGT1";
const RESPONSE_MAGIC = "PGTB";
const U16 = 65535;
const U8 = 255;

// The four characters at `at`.
function magicAt(bytes, at) {
  return String.fromCharCode(bytes[at], bytes[at + 1], bytes[at + 2], bytes[at + 3]);
}

// The value a log code stands for (null for code 0), the twin of
// tilepack.py's `_decode_log`.
function decodeLog(code, range, top) {
  if (code === 0) return null;
  return Math.pow(10, range[0] + (code - 1) / (top - 1) * (range[1] - range[0]));
}

// One column of `count` values read with `Constructor` (a typed array) from
// `bytes` at `offset`; copies, so the offset need not be aligned.
function column(bytes, offset, count, Constructor) {
  const size = count * Constructor.BYTES_PER_ELEMENT;
  const copy = bytes.slice(offset, offset + size);
  if (copy.length !== size) throw new Error("a packed node ends early");
  return new Constructor(copy.buffer);
}

// One group of star columns from `start`: the count; each axis's origin and step (f64); the three position columns (u16 steps);
// the luminosity (a u16 log code); the temperature, the radius, the class letter and the charted byte (u8 each: the charted flag
// in bit 0, the tier above it); then the ids, in one of three kinds (0: whole numbers as two u32 halves, 1: text of one width,
// 2: a JSON list). Returns `{ stars, end }`, `end` the offset after the group; a count of 0 is the count alone.
function readStars(bytes, view, start) {
  let at = start;
  const count = view.getUint32(at, true);
  at += 4;
  if (!count) return { stars: [], end: at };
  const axes = [];
  for (let i = 0; i < 3; i++) {
    axes.push([view.getFloat64(at, true), view.getFloat64(at + 8, true)]);
    at += 16;
  }
  const positions = [];
  for (let i = 0; i < 3; i++) {
    positions.push(column(bytes, at, count, Uint16Array));
    at += 2 * count;
  }
  const luminosity = column(bytes, at, count, Uint16Array);
  at += 2 * count;
  const temperature = bytes.subarray(at, at + count);
  at += count;
  const radius = bytes.subarray(at, at + count);
  at += count;
  const classes = bytes.subarray(at, at + count);
  at += count;
  const charted = bytes.subarray(at, at + count);
  at += count;
  const kind = bytes[at];
  at += 1;
  let ids;
  if (kind === 0) {
    const low = column(bytes, at, count, Uint32Array);
    at += 4 * count;
    const high = column(bytes, at, count, Uint32Array);
    at += 4 * count;
    ids = (i) => low[i] + high[i] * 4294967296;
  } else if (kind === 1) {
    const width = bytes[at];
    at += 1;
    const text = new TextDecoder("ascii").decode(bytes.subarray(at, at + width * count));
    at += width * count;
    ids = (i) => text.substr(i * width, width);
  } else if (kind === 2) {
    const length = view.getUint32(at, true);
    at += 4;
    const list = JSON.parse(new TextDecoder("utf-8").decode(bytes.subarray(at, at + length)));
    at += length;
    ids = (i) => list[i];
  } else {
    throw new Error("a packed node has an unknown id kind");
  }
  if (at > bytes.length) throw new Error("a packed node ends early");

  const stars = new Array(count);
  for (let i = 0; i < count; i++) {
    const star = {
      id: ids(i),
      x: axes[0][0] + positions[0][i] * axes[0][1],
      y: axes[1][0] + positions[1][i] * axes[1][1],
      z: axes[2][0] + positions[2][i] * axes[2][1],
      luminosity_sol: decodeLog(luminosity[i], LUMINOSITY_LOG_RANGE, U16) || 0,
    };
    const t = decodeLog(temperature[i], TEMPERATURE_LOG_RANGE, U8);
    if (t !== null) star.temperature_k = t;
    const r = decodeLog(radius[i], RADIUS_LOG_RANGE, U8);
    if (r !== null) star.radius_sol = r;
    if (classes[i]) star.star_type = String.fromCharCode(classes[i]);
    star.charted = (charted[i] & 1) === 1;
    if (charted[i] >> 1) star.tier = charted[i] >> 1;
    stars[i] = star;
  }
  return { stars, end: at };
}

// A packed node (a Uint8Array) as the node object the page reads: `stars`
// and `generated` (a star's `charted` is true when its system is known), and
// the JSON sections as sent. Throws on bytes that are not one whole node.
export function unpackNode(bytes) {
  if (bytes.length < 8 || magicAt(bytes, 0) !== MAGIC) throw new Error("not a packed node");
  const view = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);
  const metaLength = view.getUint32(4, true);
  const metaEnd = 8 + metaLength;
  if (metaEnd > bytes.length) throw new Error("a packed node ends early");
  const node = JSON.parse(new TextDecoder("utf-8").decode(bytes.subarray(8, metaEnd)));
  let at = metaEnd;
  for (const section of ["stars", "generated"]) {
    const read = readStars(bytes, view, at);
    node[section] = read.stars;
    at = read.end;
  }
  if (at !== bytes.length) throw new Error("a packed node has bytes left over");
  // The stars that have a name carry it in the JSON, by id (the columns hold no text, MAP.298).
  if (node.names) {
    for (const section of ["stars", "generated"]) {
      for (const star of node[section]) {
        const name = node.names[String(star.id)];
        if (name) star.name = name;
      }
    }
  }
  // A charted star's system rides the same way (MAP.122): the page's "View system" and its ☆ need the id.
  if (node.systems) {
    for (const section of ["stars", "generated"]) {
      for (const star of node[section]) {
        const system = node.systems[String(star.id)];
        if (system !== undefined && system !== null) star.system_id = system;
      }
    }
  }
  return node;
}

// A `/galaxy/nodes` body (an ArrayBuffer or Uint8Array) as
// `{ header, packed: Map key -> Uint8Array, nodes: { key: node } }`: the
// header without its `nodes` list, each node's own bytes (what the node
// store keeps) and the nodes read.
export function unpackResponse(body) {
  const bytes = body instanceof Uint8Array ? body : new Uint8Array(body);
  if (bytes.length < 8 || magicAt(bytes, 0) !== RESPONSE_MAGIC) throw new Error("not a packed node response");
  const view = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);
  const headerEnd = 8 + view.getUint32(4, true);
  if (headerEnd > bytes.length) throw new Error("a packed node response ends early");
  const header = JSON.parse(new TextDecoder("utf-8").decode(bytes.subarray(8, headerEnd)));
  const listed = header.nodes || [];
  delete header.nodes;
  const packed = new Map();
  const nodes = {};
  let at = headerEnd;
  for (const [key, length] of listed) {
    if (at + length > bytes.length) throw new Error("a packed node response ends early");
    const part = bytes.slice(at, at + length);
    packed.set(key, part);
    nodes[key] = unpackNode(part);
    at += length;
  }
  return { header, packed, nodes };
}

// MAP.364: what an unfinished `/galaxy/nodes` body already holds. `bytes` is the body so far; `listed` is what the first call returned (or
// null). Returns `{ listed, keys }`: the node list once the header is whole (null before), and the keys of the nodes whose bytes are all
// in. A body that is not a packed response throws, as `unpackResponse` does.
export function nodesSoFar(bytes, listed) {
  if (!listed) {
    if (bytes.length < 8) return { listed: null, keys: [] };
    if (magicAt(bytes, 0) !== RESPONSE_MAGIC) throw new Error("not a packed node response");
    const view = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);
    const headerEnd = 8 + view.getUint32(4, true);
    if (headerEnd > bytes.length) return { listed: null, keys: [] };
    const header = JSON.parse(new TextDecoder("utf-8").decode(bytes.subarray(8, headerEnd)));
    listed = { ends: [], keys: [] };
    let at = headerEnd;
    for (const [key, length] of header.nodes || []) {
      at += length;
      listed.keys.push(key);
      listed.ends.push(at);
    }
  }
  const keys = [];
  for (let i = 0; i < listed.keys.length && listed.ends[i] <= bytes.length; i++) keys.push(listed.keys[i]);
  return { listed, keys };
}

// The whole body of a response, read as it comes: `onKeys(keys)` is called with the keys of nodes that have fully arrived since the last
// call. Falls back to one read where the browser gives no stream. Resolves to the body as an ArrayBuffer.
export async function readNodeBody(response, onKeys) {
  if (!response.body || !response.body.getReader) {
    const whole = await response.arrayBuffer();
    if (onKeys) onKeys(nodesSoFar(new Uint8Array(whole), null).keys);
    return whole;
  }
  const reader = response.body.getReader();
  let bytes = new Uint8Array(0);
  let listed = null;
  let told = 0;
  for (;;) {
    const { done, value } = await reader.read();
    if (done) break;
    const grown = new Uint8Array(bytes.length + value.length);
    grown.set(bytes, 0);
    grown.set(value, bytes.length);
    bytes = grown;
    if (onKeys) {
      const seen = nodesSoFar(bytes, listed);
      listed = seen.listed;
      if (seen.keys.length > told) {
        onKeys(seen.keys.slice(told));
        told = seen.keys.length;
      }
    }
  }
  return bytes.buffer.slice(bytes.byteOffset, bytes.byteOffset + bytes.byteLength);
}
