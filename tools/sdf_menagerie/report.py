"""The menagerie's report: ``index.html`` (a thumbnail per mesh, the
measurements and the checks) and ``viewer.html`` (an interactive viewer).

Data travels as ``<script>`` files rather than fetched JSON, so the report
works opened straight from disk: ``results.js`` sets ``MENAGERIE``, and
each ``meshes/*.js`` calls ``menagerieMesh(key, data)`` when the viewer
loads it.
"""

import json
from pathlib import Path

from .runner import _json_default


def compare(records, baseline):
    """Regressions against a baseline run's records: a list of
    ``(instance, message)``."""
    old = {r["name"]: r for r in baseline}
    rank = {"pass": 0, "warn": 1, "fail": 2, "error": 3, "timeout": 3}
    out = []
    for r in records:
        b = old.get(r["name"])
        if b is None:
            continue
        if rank.get(r["status"], 3) > rank.get(b["status"], 3):
            out.append((r["name"], f"status {b['status']} -> {r['status']}"))
        was = {(c[1], c[2].split(":")[0]) for c in b.get("checks", [])}
        for lvl, check, msg in r.get("checks", []):
            if lvl == "fail" and (check, msg.split(":")[0]) not in was:
                out.append((r["name"], f"new: {msg}"))
        for mode in ("adaptive", "adaptive+simplify"):
            a, z = b.get("modes", {}).get(mode), r.get("modes", {}).get(mode)
            if not a or not z:
                continue
            if z["triangles"] > 1.2 * a["triangles"]:
                out.append((r["name"], f"{mode}: triangles "
                            f"{a['triangles']} -> {z['triangles']}"))
            if z["seconds"] > 1.5 * a["seconds"] + 0.5:
                out.append((r["name"], f"{mode}: time {a['seconds']:.1f}s "
                            f"-> {z['seconds']:.1f}s"))
            ea, ez = a.get("error"), z.get("error")
            if ea and ez and ez[1] > 1.5 * ea[1] + 0.005:
                out.append((r["name"], f"{mode}: p99 |f| {ea[1]:.3f} -> "
                            f"{ez[1]:.3f} cells"))
    return out


def write(out, records, meta, regressions=()):
    out = Path(out)
    payload = {"meta": meta, "records": records,
               "regressions": [list(x) for x in regressions]}
    (out / "results.json").write_text(
        json.dumps(records, indent=1, default=_json_default))
    (out / "results.js").write_text(
        "window.MENAGERIE = " + json.dumps(payload, default=_json_default)
        + ";\n")
    (out / "index.html").write_text(INDEX)
    (out / "viewer.html").write_text(VIEWER)
    return out / "index.html"


_STYLE = r"""
:root {
  --bg: #f6f7f9; --panel: #ffffff; --ink: #1d2330; --muted: #5f6b7d;
  --line: #dde2ea; --accent: #2f6fd6; --pass: #1f8a4c; --warn: #b7791f;
  --fail: #c53030; --error: #6b46c1; --chip: #eef1f5; --thumb: #eceff4;
}
@media (prefers-color-scheme: dark) {
  :root:not([data-theme="light"]) {
    --bg: #14171c; --panel: #1c2028; --ink: #e6e9ef; --muted: #98a2b3;
    --line: #2c323d; --accent: #6ea0ff; --pass: #48bb78; --warn: #ecc94b;
    --fail: #fc8181; --error: #b794f4; --chip: #262b35; --thumb: #232832;
  }
}
:root[data-theme="dark"] {
  --bg: #14171c; --panel: #1c2028; --ink: #e6e9ef; --muted: #98a2b3;
  --line: #2c323d; --accent: #6ea0ff; --pass: #48bb78; --warn: #ecc94b;
  --fail: #fc8181; --error: #b794f4; --chip: #262b35; --thumb: #232832;
}
* { box-sizing: border-box; }
body { margin: 0; background: var(--bg); color: var(--ink);
  font: 14px/1.45 system-ui, -apple-system, "Segoe UI", sans-serif; }
a { color: var(--accent); text-decoration: none; }
a:hover { text-decoration: underline; }
.mono { font-family: ui-monospace, SFMono-Regular, Menlo, monospace;
  font-size: 12px; }
.badge { display: inline-block; padding: 1px 8px; border-radius: 999px;
  font-size: 11px; font-weight: 600; text-transform: uppercase;
  letter-spacing: .04em; color: #fff; }
.b-pass { background: var(--pass); } .b-warn { background: var(--warn); }
.b-fail { background: var(--fail); } .b-error, .b-timeout {
  background: var(--error); }
.lvl-fail { color: var(--fail); } .lvl-warn { color: var(--warn); }
.lvl-info { color: var(--muted); }
"""

INDEX = r"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>SDF Mesher Menagerie</title>
<style>""" + _STYLE + r"""
header { padding: 20px 16px 8px; max-width: 1400px; margin: 0 auto; }
h1 { margin: 0 0 4px; font-size: 22px; }
.sub { color: var(--muted); }
.summary { display: flex; gap: 10px; flex-wrap: wrap; margin: 14px 0 6px; }
.tile { background: var(--panel); border: 1px solid var(--line);
  border-radius: 10px; padding: 8px 14px; min-width: 92px; }
.tile b { display: block; font-size: 20px; }
.tile span { color: var(--muted); font-size: 12px; }
.controls { display: flex; gap: 8px; flex-wrap: wrap; align-items: center;
  padding: 8px 16px; max-width: 1400px; margin: 0 auto; position: sticky;
  top: 0; background: var(--bg); z-index: 2;
  border-bottom: 1px solid var(--line); }
.controls input, .controls select { background: var(--panel);
  color: var(--ink); border: 1px solid var(--line); border-radius: 8px;
  padding: 6px 10px; font: inherit; }
.chip { background: var(--chip); border: 1px solid var(--line);
  border-radius: 999px; padding: 4px 10px; cursor: pointer;
  user-select: none; color: var(--ink); font: inherit; }
.chip[aria-pressed="true"] { border-color: var(--accent);
  box-shadow: inset 0 0 0 1px var(--accent); }
main { max-width: 1400px; margin: 0 auto; padding: 12px 16px 40px; }
.card { background: var(--panel); border: 1px solid var(--line);
  border-radius: 12px; margin: 0 0 14px; overflow: hidden; }
.card-h { display: flex; gap: 10px; align-items: baseline; flex-wrap: wrap;
  padding: 10px 14px; border-bottom: 1px solid var(--line); }
.card-h h2 { font-size: 15px; margin: 0; }
.card-h .cat { color: var(--muted); font-size: 12px; }
.card-h .right { margin-left: auto; color: var(--muted); font-size: 12px; }
.notes { color: var(--muted); padding: 6px 14px 0; font-size: 13px; }
.modes { display: grid; grid-template-columns: repeat(auto-fill,
  minmax(190px, 1fr)); gap: 10px; padding: 10px 14px; }
.mode { border: 1px solid var(--line); border-radius: 10px;
  overflow: hidden; background: var(--thumb); }
.mode a.th { display: block; aspect-ratio: 1; }
.mode img { width: 100%; height: 100%; object-fit: contain;
  display: block; }
.mode .m { background: var(--panel); padding: 6px 8px; font-size: 12px;
  border-top: 1px solid var(--line); }
.mode .m b { font-size: 12px; }
.mode .m div { display: flex; justify-content: space-between; gap: 6px; }
.mode .m span:first-child { color: var(--muted); }
.checks { padding: 0 14px 10px; margin: 0; list-style: none;
  font-size: 12.5px; }
.err { white-space: pre-wrap; padding: 10px 14px; margin: 0;
  max-height: 220px; overflow: auto; }
.regress { background: var(--panel); border: 1px solid var(--fail);
  border-radius: 10px; padding: 10px 14px; margin: 0 0 14px; }
.empty { color: var(--muted); padding: 30px; text-align: center; }
</style></head><body>
<header>
  <h1>SDF mesher menagerie</h1>
  <div class="sub" id="sub"></div>
  <div class="summary" id="summary"></div>
</header>
<div class="controls">
  <input id="q" type="search" placeholder="Filter by name…"
    aria-label="Filter by name">
  <select id="cat" aria-label="Category"></select>
  <span id="chips"></span>
  <select id="sort" aria-label="Sort">
    <option value="order">Registry order</option>
    <option value="status">Worst first</option>
    <option value="time">Slowest first</option>
    <option value="ratio">Adaptive saving</option>
  </select>
</div>
<main id="list"></main>
<script src="results.js"></script>
<script>
const D = window.MENAGERIE, R = D.records, M = D.meta;
const esc = s => String(s).replace(/[&<>"]/g,
  c => ({"&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;"})[c]);
const fmt = (x, d = 3) => x == null ? "–" : (+x).toFixed(d);
const topo = t => t ? `${t.surfaces}·g${t.genus ?? "?"}` : "–";
const rank = {pass: 0, warn: 1, fail: 2, error: 3, timeout: 3};
document.getElementById("sub").textContent =
  `${M.tier} tier · ${R.length} instances · ${M.started} · ${M.git} · ` +
  (M.rejudged ? "checks recomputed from saved results" :
   `${M.run_now} meshed in ${(M.seconds / 60).toFixed(1)} min with ` +
   `${M.jobs} workers`);
const counts = {};
R.forEach(r => counts[r.status] = (counts[r.status] || 0) + 1);
document.getElementById("summary").innerHTML =
  ["pass", "warn", "fail", "error", "timeout"].filter(s => counts[s])
  .map(s => `<div class="tile"><b class="lvl-${s}">${counts[s]}</b>` +
    `<span>${s}</span></div>`).join("") +
  (() => { let u = 0, a = 0; R.forEach(r => { const m = r.modes || {};
    if (m.uniform && m["adaptive+simplify"]) { u += m.uniform.triangles;
      a += m["adaptive+simplify"].triangles; } });
    return u ? `<div class="tile"><b>${(u / a).toFixed(1)}×</b>` +
      `<span>fewer triangles, adaptive+simplify</span></div>` : ""; })();
const cats = [...new Set(R.map(r => r.category).filter(Boolean))];
document.getElementById("cat").innerHTML = `<option value="">All ` +
  `categories</option>` + cats.map(c => `<option>${esc(c)}</option>`)
  .join("");
const active = new Set(["pass", "warn", "fail", "error", "timeout"]);
document.getElementById("chips").innerHTML =
  ["pass", "warn", "fail", "error"].map(s => `<button class="chip" ` +
    `aria-pressed="true" data-s="${s}">${s} ${counts[s] || 0}</button>`)
  .join(" ");
document.querySelectorAll(".chip").forEach(b => b.onclick = () => {
  const on = b.getAttribute("aria-pressed") !== "true";
  b.setAttribute("aria-pressed", on);
  const s = b.dataset.s;
  (s === "error" ? [s, "timeout"] : [s]).forEach(
    x => on ? active.add(x) : active.delete(x));
  draw();
});
function card(r) {
  const head = `<div class="card-h"><span class="badge b-${r.status}">` +
    `${r.status}</span><h2>${esc(r.name)}</h2><span class="cat">` +
    `${esc(r.category || "")}${r.subcell ? " · sub-cell by design" : ""}` +
    `</span><span class="right">${r.cell ? `cell ${fmt(r.cell, 4)} mm · ` +
    `${r.counts.join("×")}` : ""}${r.peak_mb ? ` · ` +
    `${r.peak_mb.toFixed(0)} MB` : ""} · ${fmt(r.seconds, 1)} s</span></div>`;
  if (!r.modes) return `<div class="card">${head}<pre class="err mono">` +
    `${esc(r.error || "")}</pre></div>`;
  const ex = r.expect ? `expected ${r.expect.surfaces} surfaces, genus ` +
    `${r.expect.genus ?? "?"} (${r.expect.source})` : "no topology oracle";
  const ref = r.reference && r.reference.topology ?
    ` · reference ${topo(r.reference.topology)}` : "";
  const modes = Object.entries(r.modes).map(([k, m]) => {
    const link = m.mesh ? `viewer.html?i=${encodeURIComponent(r.name)}` +
      `&m=${encodeURIComponent(k)}` : null;
    const img = `<img loading="lazy" src="${m.thumb}" alt="${esc(k)} ` +
      `mesh of ${esc(r.name)}">`;
    const bad = Object.values(m.defects).reduce((a, b) => a + b, 0);
    return `<div class="mode">${link ? `<a class="th" href="${link}" ` +
      `title="Open in the viewer">${img}</a>` : img}<div class="m">` +
      `<div><b>${esc(k)}${m.cell && r.cell && m.cell < r.cell ? ` · cell ` +
        fmt(m.cell, 3) : ""}</b><span class="mono">` +
      `${m.triangles.toLocaleString()}` +
      `</span></div><div><span>topology</span><span class="mono">` +
      `${topo(m.topology)}</span></div><div><span>|f| p99 / max</span>` +
      `<span class="mono">${m.error ? fmt(m.error[1]) + " / " +
        fmt(m.error[2]) : "–"}</span></div><div><span>missed max</span>` +
      `<span class="mono">${m.coverage ? fmt(m.coverage[1], 2) : "–"}` +
      `</span></div><div><span>defects</span><span class="mono ` +
      `${bad ? "lvl-fail" : ""}">${bad}</span></div><div><span>time` +
      `</span><span class="mono">${fmt(m.seconds, 2)} s</span></div>` +
      `</div></div>`;
  }).join("");
  const checks = (r.checks || []).map(([l, c, m]) => `<li class="lvl-${l}">` +
    `<b>${l}</b> ${esc(c)}: ${esc(m)}</li>`).join("");
  return `<div class="card">${head}<div class="notes">${esc(r.notes || "")}` +
    ` <span class="mono">${ex}${ref}</span></div><div class="modes">` +
    `${modes}</div><ul class="checks">${checks}</ul></div>`;
}
function ratio(r) { const m = r.modes || {};
  return m.uniform && m["adaptive+simplify"] ?
    m.uniform.triangles / m["adaptive+simplify"].triangles : 0; }
function draw() {
  const q = document.getElementById("q").value.toLowerCase();
  const c = document.getElementById("cat").value;
  const s = document.getElementById("sort").value;
  let rows = R.filter(r => active.has(r.status) &&
    (!c || r.category === c) && r.name.toLowerCase().includes(q));
  if (s === "status") rows = [...rows].sort((a, b) =>
    rank[b.status] - rank[a.status]);
  if (s === "time") rows = [...rows].sort((a, b) => b.seconds - a.seconds);
  if (s === "ratio") rows = [...rows].sort((a, b) => ratio(b) - ratio(a));
  const reg = D.regressions.length ? `<div class="regress"><b>` +
    `${D.regressions.length} regressions against ${esc(M.baseline)}</b>` +
    `<ul>${D.regressions.map(([n, m]) => `<li><b>${esc(n)}</b> ` +
    `${esc(m)}</li>`).join("")}</ul></div>` : "";
  document.getElementById("list").innerHTML = reg + (rows.length ?
    rows.map(card).join("") : `<div class="empty">Nothing matches.</div>`);
}
["q", "cat", "sort"].forEach(id =>
  document.getElementById(id).addEventListener("input", draw));
draw();
</script></body></html>
"""

VIEWER = r"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Menagerie Mesh Viewer</title>
<style>""" + _STYLE + r"""
html, body { height: 100%; overflow: hidden; }
#app { display: grid; grid-template-columns: 1fr 320px; height: 100%; }
#view { position: relative; min-width: 0; }
canvas { display: block; }
aside { background: var(--panel); border-left: 1px solid var(--line);
  overflow: auto; padding: 12px 14px; }
aside h1 { font-size: 16px; margin: 4px 0; word-break: break-word; }
.row { display: flex; gap: 6px; flex-wrap: wrap; margin: 8px 0; }
button, select { background: var(--chip); color: var(--ink);
  border: 1px solid var(--line); border-radius: 8px; padding: 5px 9px;
  font: inherit; cursor: pointer; }
button[aria-pressed="true"] { border-color: var(--accent);
  box-shadow: inset 0 0 0 1px var(--accent); }
label { display: flex; align-items: center; gap: 6px; margin: 6px 0; }
input[type=range] { flex: 1; }
table { width: 100%; border-collapse: collapse; font-size: 12.5px; }
td { padding: 3px 0; border-bottom: 1px solid var(--line); }
td:last-child { text-align: right; }
.h { color: var(--muted); font-size: 12px; margin-top: 14px;
  text-transform: uppercase; letter-spacing: .05em; }
.hint { position: absolute; left: 10px; bottom: 8px; color: var(--muted);
  font-size: 12px; pointer-events: none; }
#busy { position: absolute; inset: 0; display: grid; place-items: center;
  color: var(--muted); pointer-events: none; }
.checks { padding-left: 16px; font-size: 12.5px; }
@media (max-width: 760px) {
  html, body { overflow: auto; }
  #app { grid-template-columns: 1fr; grid-template-rows: 60vh auto;
    height: auto; }
  aside { border-left: 0; border-top: 1px solid var(--line); }
}
</style>
<script type="importmap">
{"imports": {
  "three": "https://cdn.jsdelivr.net/npm/three@0.160.0/build/three.module.js",
  "three/addons/": "https://cdn.jsdelivr.net/npm/three@0.160.0/examples/jsm/"
}}
</script>
</head><body>
<div id="app">
  <div id="view"><div id="busy">Loading…</div>
    <div class="hint">drag to rotate · scroll to zoom · right-drag to pan ·
      keys 1–4 switch mesh · W wireframe · F fit</div></div>
  <aside>
    <div class="row"><a href="index.html">← all cases</a>
      <span style="margin-left:auto"></span>
      <button id="prev" title="Previous case">‹</button>
      <button id="next" title="Next case">›</button></div>
    <h1 id="title"></h1>
    <div id="sub" class="mono" style="color:var(--muted)"></div>
    <div class="row" id="modes"></div>
    <div class="row">
      <button id="wire" aria-pressed="false">Wireframe</button>
      <button id="defects" aria-pressed="true">Defects</button>
      <button id="fit">Fit</button>
    </div>
    <div class="h">Section</div>
    <label><select id="axis"><option value="-1">off</option>
      <option value="0">x</option><option value="1">y</option>
      <option value="2">z</option></select>
      <input id="cut" type="range" min="0" max="1" step="0.001" value="0.5"
        aria-label="Section position"></label>
    <div class="h">This mesh</div>
    <table id="stats"></table>
    <div class="h">Checks</div>
    <ul class="checks" id="checks"></ul>
    <p class="mono" style="color:var(--muted)">Grey: outside of the part.
      Red: a face seen from behind (inside, through a hole or a section).
      Bright red lines: edges used by other than two triangles; red
      crosses: pinched vertices.</p>
  </aside>
</div>
<script src="results.js"></script>
<script type="module">
import * as THREE from "three";
import { OrbitControls } from "three/addons/controls/OrbitControls.js";

const D = window.MENAGERIE, R = D.records;
const q = new URLSearchParams(location.search);
const idx = Math.max(0, R.findIndex(r => r.name === q.get("i")));
const rec = R[idx];
const modes = Object.keys(rec.modes || {}).filter(k => rec.modes[k].mesh);
let mode = modes.includes(q.get("m")) ? q.get("m") : modes[0];
const esc = s => String(s).replace(/[&<>"]/g,
  c => ({"&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;"})[c]);
document.title = rec.name + " · Menagerie Mesh Viewer";
document.getElementById("title").textContent = rec.name;
document.getElementById("sub").textContent =
  `${rec.category} · ${rec.status} · cell ${(+rec.cell).toFixed(4)} mm`;
const go = d => { const r = R[(idx + d + R.length) % R.length];
  location.search = `?i=${encodeURIComponent(r.name)}&m=` +
    encodeURIComponent(mode); };
document.getElementById("prev").onclick = () => go(-1);
document.getElementById("next").onclick = () => go(1);
document.getElementById("checks").innerHTML = (rec.checks || []).map(
  ([l, c, m]) => `<li class="lvl-${l}"><b>${l}</b> ${esc(c)}: ${esc(m)}` +
  `</li>`).join("") || "<li>none</li>";

const view = document.getElementById("view");
const renderer = new THREE.WebGLRenderer({ antialias: true, alpha: true });
renderer.setPixelRatio(Math.min(devicePixelRatio, 2));
renderer.localClippingEnabled = true;
view.prepend(renderer.domElement);
const scene = new THREE.Scene();
const camera = new THREE.PerspectiveCamera(35, 1, 0.01, 1e5);
camera.up.set(0, 0, 1);
const controls = new OrbitControls(camera, renderer.domElement);
controls.enableDamping = true;
scene.add(new THREE.HemisphereLight(0xffffff, 0x445066, 1.6));
const key = new THREE.DirectionalLight(0xffffff, 1.6);
camera.add(key); key.position.set(-1, 2, 3); scene.add(camera);

const plane = new THREE.Plane(new THREE.Vector3(1, 0, 0), 0);
const planes = [];
const front = new THREE.MeshStandardMaterial({ color: 0x9fb3cc,
  roughness: .55, metalness: .05, flatShading: true, side: THREE.FrontSide,
  polygonOffset: true, polygonOffsetFactor: 1, polygonOffsetUnits: 1,
  clippingPlanes: planes });
const back = new THREE.MeshStandardMaterial({ color: 0xd9443a,
  roughness: .8, flatShading: true, side: THREE.BackSide,
  polygonOffset: true, polygonOffsetFactor: 4, polygonOffsetUnits: 4,
  clippingPlanes: planes });
const wireMat = new THREE.MeshBasicMaterial({ color: 0x1b2230,
  wireframe: true, transparent: true, opacity: .35,
  clippingPlanes: planes });
const defMat = new THREE.LineBasicMaterial({ color: 0xff1a1a,
  depthTest: false });
let group = null, box = null;
const cache = {};
window.menagerieMesh = (k, d) => { cache[k] = d; };
const b64 = (s, T) => { const bin = atob(s), u = new Uint8Array(bin.length);
  for (let i = 0; i < bin.length; i++) u[i] = bin.charCodeAt(i);
  return new T(u.buffer); };
function load(m) {
  const src = rec.modes[m].mesh, k = src.split("/").pop().replace(".js", "");
  if (cache[k]) return Promise.resolve(cache[k]);
  return new Promise((ok, fail) => { const s = document.createElement(
    "script"); s.src = src; s.onload = () => ok(cache[k]);
    s.onerror = fail; document.head.appendChild(s); });
}
let first = true;
async function show(m) {
  mode = m;
  document.getElementById("busy").style.display = "grid";
  document.querySelectorAll("#modes button").forEach(b =>
    b.setAttribute("aria-pressed", b.dataset.m === m));
  const d = await load(m);
  if (group) { scene.remove(group);
    group.traverse(o => o.geometry && o.geometry.dispose()); }
  const g = new THREE.BufferGeometry();
  g.setAttribute("position", new THREE.BufferAttribute(
    b64(d.positions, Float32Array), 3));
  g.setIndex(new THREE.BufferAttribute(b64(d.indices, Uint32Array), 1));
  g.computeBoundingBox();
  group = new THREE.Group();
  group.add(new THREE.Mesh(g, front), new THREE.Mesh(g, back));
  const wire = new THREE.Mesh(g, wireMat);
  wire.visible = pressed("wire"); wire.name = "wire"; group.add(wire);
  const dp = b64(d.defects, Float32Array);
  if (dp.length) { const dg = new THREE.BufferGeometry();
    dg.setAttribute("position", new THREE.BufferAttribute(dp, 3));
    const lines = new THREE.LineSegments(dg, defMat);
    lines.renderOrder = 10; lines.name = "defects";
    lines.visible = pressed("defects"); group.add(lines); }
  scene.add(group);
  box = g.boundingBox;
  if (first) { fit(); first = false; }
  section();
  stats();
  history.replaceState(null, "", `?i=${encodeURIComponent(rec.name)}` +
    `&m=${encodeURIComponent(m)}`);
  document.getElementById("busy").style.display = "none";
}
function fit() {
  const c = box.getCenter(new THREE.Vector3());
  const r = box.getSize(new THREE.Vector3()).length() / 2;
  const dir = new THREE.Vector3(1, -1.35, .95).normalize();
  camera.position.copy(c).addScaledVector(dir, r / Math.sin(
    THREE.MathUtils.degToRad(camera.fov / 2)) * 1.05);
  camera.near = r / 100; camera.far = r * 100;
  camera.updateProjectionMatrix();
  controls.target.copy(c); controls.update();
}
function section() {
  const a = +document.getElementById("axis").value;
  planes.length = 0;
  if (a >= 0 && box) {
    const t = +document.getElementById("cut").value;
    const n = new THREE.Vector3(); n.setComponent(a, -1);
    const lo = box.min.getComponent(a), hi = box.max.getComponent(a);
    plane.normal.copy(n); plane.constant = lo + t * (hi - lo);
    planes.push(plane);
  }
  [front, back, wireMat].forEach(mt => mt.needsUpdate = true);
}
const pressed = id => document.getElementById(id)
  .getAttribute("aria-pressed") === "true";
function toggle(id, name) {
  const b = document.getElementById(id), on = !pressed(id);
  b.setAttribute("aria-pressed", on);
  const o = group && group.getObjectByName(name); if (o) o.visible = on;
}
function stats() {
  const m = rec.modes[mode], f = (x, d = 3) => x == null ? "–" :
    (+x).toFixed(d);
  const bad = Object.entries(m.defects).filter(([, v]) => v)
    .map(([k, v]) => `${v} ${k}`).join(", ") || "none";
  const rows = [["triangles", m.triangles.toLocaleString()],
    ["vertices", m.vertices.toLocaleString()],
    ["surfaces · genus", `${m.topology.surfaces} · ` +
      `${m.topology.genus ?? "?"}`],
    ["islands", String(m.topology.islands ?? 0)],
    ["expected", rec.expect ? `${rec.expect.surfaces} · ` +
      `${rec.expect.genus ?? "?"} (${rec.expect.source})` : "–"],
    ["|f| p50 / p99 / max", m.error ? m.error.map(x => f(x)).join(" / ")
      : "–"],
    ["missed p99 / max", m.coverage ? f(m.coverage[0], 2) + " / " +
      f(m.coverage[1], 2) : "–"],
    ["volume mm³", f(m.volume, 2)], ["defects", bad],
    ["time", f(m.seconds, 2) + " s"]];
  document.getElementById("stats").innerHTML = rows.map(([a, b]) =>
    `<tr><td>${a}</td><td class="mono">${esc(b)}</td></tr>`).join("") +
    `<tr><td colspan="2" style="color:var(--muted)">|f| and missed are ` +
    `in cells</td></tr>`;
}
document.getElementById("modes").innerHTML = modes.map((m, i) =>
  `<button data-m="${esc(m)}" title="key ${i + 1}">${esc(m)}</button>`)
  .join("");
document.querySelectorAll("#modes button").forEach(b =>
  b.onclick = () => show(b.dataset.m));
document.getElementById("wire").onclick = () => toggle("wire", "wire");
document.getElementById("defects").onclick = () =>
  toggle("defects", "defects");
document.getElementById("fit").onclick = fit;
document.getElementById("axis").oninput = section;
document.getElementById("cut").oninput = section;
addEventListener("keydown", e => {
  if (e.target.tagName === "INPUT" || e.target.tagName === "SELECT") return;
  const n = +e.key; if (n >= 1 && n <= modes.length) show(modes[n - 1]);
  if (e.key === "w") document.getElementById("wire").click();
  if (e.key === "f") fit();
});
function resize() { const r = view.getBoundingClientRect();
  renderer.setSize(r.width, r.height); camera.aspect = r.width / r.height;
  camera.updateProjectionMatrix(); }
new ResizeObserver(resize).observe(view); resize();
renderer.setAnimationLoop(() => { controls.update();
  renderer.render(scene, camera); });
if (modes.length) show(mode);
else document.getElementById("busy").textContent = "No mesh to show.";
</script></body></html>
"""
