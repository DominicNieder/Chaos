// =====================================================================================
// Slide "Return map T: Σ → Σ"
//
// Starts exactly like the Poincaré-map slide (the section Σ = {x = 0, pₓ > 0} seen
// face-on in (y, p_y)). With each click (reveal.js fragment) it
//   1. tilts the section into a slight 3D view (x, y, p_y), and then
//   2. shows the iterates v, Tv, T²v, … of single trajectories: the trajectory arc
//      from Tⁿ⁻¹v to Tⁿv is drawn, and the new point gets its label.
//
// What is shown, and in which order, is the list SETTINGS.steps (block 1):
// delete or reorder lines there – nothing else needs to change.
//
// Data (read directly as JSON, no preprocessing):
//   poincare-map/map/k.json          background map (y, py) – as on slide 4
//   poincare-map/detail/traj/k.json  trajectory k from v through a few returns – the arcs
//                                    (detail/trajectory/k.json is accepted as well)
// The loader is block 3; it is the only place that knows the file format.
// How slides are built in general: ADDING_A_SLIDE.md.
// =====================================================================================
 
import {
  THREE, animate, attachRotation, createLineMaterial, createPointMaterial, createPolyline,
  createView, insetsFor, loadManifest, onSlide, whenReveal, P_Y_UP,
} from "./hh-scene.js";
import { buildCapGeometry, f, V } from "./hh-energy.js";
 
// ---- 1. Settings ---------------------------------------------------------------------
const SETTINGS = {
  // One entry per click. { rotate: true } tilts the view into 3D.
  // { trajectory: k, iterates: [...] } reveals iterates of trajectory k (0 = v, 1 = Tv, …).
  // Several iterates in one entry appear together. Remove lines you do not want.
  // allArcs: true → all arcs of these iterates at once, without drawing animation
  //                 (and also beyond arcsUpTo): the whole trajectory appears in one click.
  // Only ONE trajectory or periodic orbit is shown at a time: when a step shows a
  // different one, the previous one (markers, arrows, arcs) disappears.
  steps: [
    { rotate: true },
    { trajectory: 1, iterates: [0] },          // v_Ch
    { trajectory: 1, iterates: [1] },          // T v_Ch
    { trajectory: 1, iterates: [2] },          // T² v_Ch
    { trajectory: 1, iterates: [3, 4] },          // T³ v_Ch T⁴v_Ch
    { trajectory: 6, iterates: [0, 1, 2, 3, 4], allArcs: true },
    // { periodic: "A" } shows periodic orbit A (ids: SETTINGS.periodic.orbits).
    // Several at once: { periodic: ["A", "C"] }.
    { periodic: "C" },
    { periodic: "A3" },
    { periodic: "U" },
  ],
 
  // Periodic orbits from poincare-map/periodicABC/. Each file is either a trajectory
  // { t, phi: [[x, y, px, py], …] } started on Σ (drawn as it is), or only the section
  // points: { y, py }, { sec_y, sec_py } or { v: [y, py] } (also as a one-row table).
  // For points only, the phase-space orbit is computed here: RK4 from v* (pₓ > 0 from
  // H = E) through one period, i.e. until the `period`-th return, or up to T if given.
  // Optional fields in the file: E (else the manifest energy), T, trM (or tau/τ = trM − 2), prime.
  // stable: true/false overrides trM; null = take it from trM (unknown → filled marker).
  // period: the prime period; null = found from the data (first return to v*).
  periodic: {
    dir: "periodicABC/",
    orbits: [
      { id: "A",  file: "Astable.json",  label: "A",   color: "#ae87f7", stable: true,  period: null },
      { id: "A3", file: "Astable3.json", label: "A,3", color: "#ae87f7", stable: true,  period: null },
      { id: "C",  file: "Cstable.json",  label: "C",   color: "#7ec8c8", stable: true,  period: null },
      { id: "C5", file: "Cstable5.json", label: "C,5", color: "#9ed07a", stable: true,  period: null },
      { id: "U",  file: "unstable.json", label: "U",   color: "#f48484", stable: false, period: null },
    ],
    pointSize: 17,           // ● elliptic (white rim), ○ ring = hyperbolic
    lineWidth: 2.6,
    drawMs: 1400,            // the closed orbit is drawn over this time
    closeTolerance: 1e-3,    // |Tⁿv* − v*| below this counts as "back at v*" (finds the period)
    integrationStep: 0.002,  // RK4 step when the orbit is computed from v* (files with points only)
    maxTime: 400,            // give up after this time if the orbit does not return
    labelAll: true,          // label every point v*, Tv*, …; false: only v*
  },
  // Label subscript per trajectory 1…8: v_Ch, Tv_Ch, … for trajectory 1.
  labelNames: ["Ch", "R2", "R3", "R4", "R5", "R6", "R7", "R8"],
  colors: ["#f48484", "#7ec8c8", "#e8c97d", "#ae87f7", "#9ed07a", "#f0a56b", "#7ea8e8", "#e88ec5"],
 
  // Camera: face-on = the 2D Poincaré map (y to the right, p_y up); tilted = slight 3D.
  faceCamera: { azimuth: -Math.PI / 2, elevation: -Math.PI / 2, zoom: 1 },
  tiltCamera: { azimuth: -Math.PI / 2 + 0.6, elevation: -Math.PI / 2 + 0.5, zoom: 0.95 },
  rotateMs: 1600,
  arcDrawMs: 900,            // the arc Tⁿ⁻¹v → Tⁿv is drawn over this time
 
  backgroundPointSize: 2.6,  // the full Poincaré map, as on slide 4
  backgroundDimmed: 0.3,     // its brightness once the view is tilted (iterates stand out)
  iterateSize: 13,
  arcWidth: 2,
  // The plane Σ (x = 0): a rectangle around the accessible region, with a big label.
  plane: {
    margin: 0.1,             // how far the rectangle extends beyond the boundary
    color: "#3a4658",
    opacity: 0.22,           // arcs behind the plane shine through, dimmed
    edgeColor: "#9aa3b2",
    label: "Σ",              // shown at the top-left corner of the plane
  },
  boundaryColor: "#e8ebf0",  // the accessible region ½p_y² + V(0, y) ≤ E
 
  // Guide lines in the plane Σ: the axes y = 0, p_y = 0 and the extent of the boundary
  // (y = y_min, y = y_max, p_y = ±p_y,max). Legend button "Grid lines" switches them.
  guides: {
    show: true,                // initial state
    color: "#9aa3b2",
    axisOpacity: 0.55,         // y = 0, p_y = 0
    extentOpacity: 0.35,       // y_min, y_max, ±p_y,max
    width: 1,                  // CSS px
    labels: true,              // y_min = …, … at the line ends
    values: true,              // include the numbers in the labels
  },
 
  // T as a jump on Σ: a straight arrow Tⁿ⁻¹v → Tⁿv lying in the plane.
  arrows: {
    show: true,
    color: "#e8ebf0",        // colour of all arrows; null = colour of the trajectory / orbit
    labelColor: null,        // colour of the labels T, T²; null = same as the arrow
    width: 2.4,              // CSS px
    headLength: 14,          // largest head length in screen px – the same at any zoom
    headWidth: 10,           // head width belonging to that length (keeps the shape)
    headFraction: 0.25,      // head ≤ this fraction of the arrow → short arrows, small heads
    gap: 0.004,              // space left free around the points
    labels: false,           // label the arrow into Tⁿv with Tⁿ (T, T², …)
    labelsUpTo: 2,           // only the arrows of the first maps get a label: n ≤ labelsUpTo
    labelOffset: 14,         // distance of the label from the arrow's middle (screen px)
  },
  showArcs: true,            // the 3D trajectory arc Tⁿ⁻¹v → Tⁿv
  arcsUpTo: 2,               // only the first maps get an arc: n ≤ arcsUpTo (Infinity = all)
  markerLabels: false,       // labels v, Tv, T²v, … / v*, Tv*, … at the markers
};
 
const dataRoot = new URL("../../data/henon-heiles/presentation/poincare-map/", import.meta.url);
 
// ---- 2. Small helpers --------------------------------------------------------------------
async function fetchJson(path, { optional = false } = {}) {
  const response = await fetch(new URL(path, dataRoot));
  if (optional && response.status === 404) return null;
  if (!response.ok) throw new Error(`Could not load poincare-map/${path} (${response.status}).`);
  return response.json();
}
 
/** Label text: v_Ch, Tv_Ch, T²v_Ch, … as HTML. */
function iterateLabel(n, name, symbol = "v") {
  const power = n === 0 ? "" : n === 1 ? "T" : `T<sup>${n}</sup>`;
  return `${power}${symbol}<sub>${name}</sub>`;
}
 
/** Arrow label: T, T², T³, … (the arrow into Tⁿv). */
const powerLabel = n => (n === 1 ? "T" : `T<sup>${n}</sup>`);
 
/** The ids of the periodic orbits a step shows ([] for other steps). */
const periodicIds = step => (step.periodic == null ? [] : [].concat(step.periodic));
 
/**
 * A straight arrow from (y0, py0) to (y1, py1) lying in the plane x = 0: a shaft (line)
 * plus a triangular head. Returns a THREE.Group, or null if the points are too close.
 * The head size depends on the zoom (it is limited in screen pixels), so the geometry
 * is (re)built by arrow.userData.layout(scale), with scale = screen px per world unit.
 */
function createArrow(view, from, to, color) {
  const { width, headFraction, gap } = SETTINGS.arrows;
  const dy = to.y - from.y;
  const dp = to.py - from.py;
  const length = Math.hypot(dy, dp);
  if (length < 3 * gap) return null;                  // e.g. a periodic orbit: v ≈ Tv
  const [uy, up] = [dy / length, dp / length];        // unit direction in the plane
  const [ny, np] = [-up, uy];                          // perpendicular in the plane
  const x = 0.003;                                     // a hair in front of the plane
  const start = [from.y + gap * uy, from.py + gap * up];
  const tip = [to.y - gap * uy, to.py - gap * up];
 
  const group = new THREE.Group();
  const shaft = createPolyline(new Float32Array(6),
    view.trackLineMaterial(createLineMaterial({ color, linewidth: width, depthMin: 1 })));
  const headGeometry = new THREE.BufferGeometry();
  headGeometry.setAttribute("position", new THREE.BufferAttribute(new Float32Array(9), 3));
  const head = new THREE.Mesh(headGeometry, new THREE.MeshBasicMaterial({ color, side: THREE.DoubleSide }));
  head.frustumCulled = false;
  group.add(shaft, head);
  group.traverse(object => { object.renderOrder = 5; });
  group.userData.ends = [start, tip];                  // (y, p_y) of shaft start and tip
 
  group.userData.layout = scale => {
    // Head: at most headLength screen px, and at most headFraction of the arrow.
    const headLength = Math.min(SETTINGS.arrows.headLength / scale, headFraction * (length - 2 * gap));
    const headWidth = headLength * (SETTINGS.arrows.headWidth / SETTINGS.arrows.headLength);
    const base = [tip[0] - headLength * uy, tip[1] - headLength * up];
    shaft.setPositions(new Float32Array([x, ...start, x, ...base]));
    headGeometry.attributes.position.array.set([
      x, ...tip,
      x, base[0] + (headWidth / 2) * ny, base[1] + (headWidth / 2) * np,
      x, base[0] - (headWidth / 2) * ny, base[1] - (headWidth / 2) * np,
    ]);
    headGeometry.attributes.position.needsUpdate = true;
  };
  return group;
}
 
// ---- 3. Loading one trajectory (the only place that knows the file format) ----------------
// detail/traj/k.json (or detail/trajectory/k.json): { t: [...], phi: [[x, y, px, py], ...] },
// one trajectory from v (t = 0, on the section) through a few returns to the section,
// sampled every 0.01 and including the integrator's exact event points at x = 0.
 
/**
 * Returns { points: [{ y, py, t }], arcs: [Float32Array] } for trajectory k, where
 * points[0] = v, points[n] = Tⁿv, and arcs[n] holds the trajectory (x, y, p_y) from
 * Tⁿ⁻¹v to Tⁿv (arcs[0] is empty). Returns null if there is no detail file.
 */
async function loadDetail(k) {
  const trajectory = await fetchJson(`detail/traj/${k}.json`, { optional: true })
    ?? await fetchJson(`detail/trajectory/${k}.json`, { optional: true });
  if (!trajectory) return null;
  return parseTrajectory(trajectory);
}
 
/**
 * A periodic orbit from periodicABC/<file>. Returns { points: [{ y, py }] (v*, Tv*, …,
 * one prime period), curve: Float32Array (x, y, p_y) of one period or null, stable, T, trM },
 * or null if the file does not exist.
 */
async function loadPeriodic(spec, energy) {
  const path = `${SETTINGS.periodic.dir}${spec.file}`;
  let data = await fetchJson(path, { optional: true });
  if (!data) return null;
  if (Array.isArray(data)) data = data[0];                 // a table with one row
  const number = (...keys) => keys.map(key => data[key]).find(Number.isFinite) ?? null;
  const T = number("T");
  const tau = number("tau", "τ");
  const trM = number("trM") ?? (tau === null ? null : tau + 2);
  const stable = spec.stable ?? (trM === null ? null : Math.abs(trM - 2) < 2);
  const E = number("E") ?? energy;
 
  // Section points stored in the file (optional when a trajectory is stored).
  const ylist = [].concat(data.y ?? data.sec_y ?? (Array.isArray(data.v) ? [data.v[0]] : []));
  const plist = [].concat(data.py ?? data.sec_py ?? (Array.isArray(data.v) ? [data.v[1]] : []));
  const storedPoints = !Array.isArray(data.x) && ylist.length && ylist.length === plist.length &&   // x, y, px, py columns = a trajectory
    ylist.every(Number.isFinite) && plist.every(Number.isFinite)
    ? ylist.map((y, i) => ({ y, py: plist[i] })) : null;
 
  // 1. A stored trajectory (save_trajectory_data): use it as it is.
  const stored = storedTrajectory(data);
  if (stored) {
    const { points } = parseTrajectory(stored);
    let period = spec.period ?? number("prime", "period") ?? storedPoints?.length ?? null;
    if (!period) {                                       // first return to v*
      const tol = SETTINGS.periodic.closeTolerance;
      const m = points.findIndex((p, i) => i > 0 &&
        Math.hypot(p.y - points[0].y, p.py - points[0].py) < tol);
      period = m > 0 ? m : Math.max(1, points.length - 1);
    }
    period = Math.max(1, Math.min(period, points.length));
    const back = points[period];
    const end = back ? back.index : stored.phi.length;
    const xyz = [];
    for (let i = 0; i < end; i += 1) xyz.push(stored.phi[i][0], stored.phi[i][1], stored.phi[i][3]);
    if (back) xyz.push(0, back.y, back.py);
    return {
      points: storedPoints && storedPoints.length === period ? storedPoints : points.slice(0, period),
      curve: new Float32Array(xyz), stable, T, trM,
    };
  }
 
  // 2. Only the section points: compute the orbit from v* (see integrateOrbit).
  if (!storedPoints) {
    throw new Error(`poincare-map/${path}: no trajectory (t, phi) and no section points (y, py) found.`);
  }
  let points = storedPoints;
  const period = spec.period ?? number("prime", "period") ?? points.length;
  const orbit = integrateOrbit(points[0], E, period, T);
  if (!orbit) return { points, curve: null, stable, T, trM };
  // With a single stored point, the other points of the cycle come from the integration.
  if (points.length < period) points = orbit.crossings.slice(0, period);
  return { points, curve: orbit.curve, stable, T: T ?? orbit.T, trM };
}
 
/**
 * The orbit through v = (0, y, p_y) on Σ (pₓ > 0 from H = E), integrated with RK4 until
 * its `period`-th return to Σ, or up to time T if T is given (the end is then snapped to
 * the nearest return). Returns { curve: Float32Array (x, y, p_y), crossings, T } or null
 * if v is outside the section.
 */
function integrateOrbit(v, E, period, T = null) {
  const px2 = 2 * (E - V(0, v.y)) - v.py * v.py;
  if (!(px2 >= 0)) return null;
  const dt = SETTINGS.periodic.integrationStep;
  const tMax = T ? T * 1.02 : SETTINGS.periodic.maxTime;
  let u = [0, v.y, Math.sqrt(px2), v.py];
  let t = 0;
  const xyz = [0, v.y, v.py];
  const crossings = [{ y: v.y, py: v.py, t: 0 }];
  const add = (a, b, h) => a.map((value, i) => value + h * b[i]);
  while (t < tMax) {
    const k1 = f(u);
    const k2 = f(add(u, k1, dt / 2));
    const k3 = f(add(u, k2, dt / 2));
    const k4 = f(add(u, k3, dt));
    const next = u.map((value, i) => value + (dt / 6) * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]));
    t += dt;
    if (u[0] < 0 && next[0] >= 0) {                      // return to Σ (x: − → +)
      const s = -u[0] / (next[0] - u[0]);
      const hit = { y: u[1] + s * (next[1] - u[1]), py: u[3] + s * (next[3] - u[3]), t: t - dt + s * dt };
      crossings.push(hit);
      const done = T ? Math.abs(hit.t - T) < 0.05 * T : crossings.length > period;
      if (done) {
        xyz.push(0, hit.y, hit.py);
        return { curve: new Float32Array(xyz), crossings, T: hit.t };
      }
    }
    xyz.push(next[0], next[1], next[3]);
    u = next;
  }
  return { curve: new Float32Array(xyz), crossings, T: t };
}
 
/**
 * The trajectory stored in a periodic-orbit file as { t, phi } with phi[i] = [x, y, px, py],
 * or null. Accepts it at the top level or under trajectory / traj / orbit / sol, with phi
 * (or u) as rows [x, y, px, py], as 4 columns, or flat column-major (a Julia 4×N matrix);
 * or separate arrays x, y, px, py. Starts it at its first point on Σ if it begins elsewhere.
 */
function storedTrajectory(data) {
  for (const c of [data, data.trajectory, data.traj, data.orbit, data.sol]) {
    if (!c || typeof c !== "object" || Array.isArray(c)) continue;
    let phi = c.phi ?? c.u ?? c.states ?? null;
    if (!phi && [c.x, c.y, c.px, c.py].every(a => Array.isArray(a) && a.length > 1)) {
      phi = c.x.map((x, i) => [x, c.y[i], c.px[i], c.py[i]]);
    }
    if (!Array.isArray(phi) || !phi.length) continue;
    if (Number.isFinite(phi[0]) && phi.length % 4 === 0) {            // flat 4×N, column-major
      phi = Array.from({ length: phi.length / 4 }, (_, i) => phi.slice(4 * i, 4 * i + 4));
    } else if (phi.length === 4 && Array.isArray(phi[0]) && phi[0].length > 4) {  // 4 columns
      phi = phi[0].map((_, i) => [phi[0][i], phi[1][i], phi[2][i], phi[3][i]]);
    }
    if (!Array.isArray(phi[0]) || phi[0].length < 4 || phi.length < 2) continue;
    let t = c.t ?? c.time ?? c.ts;
    if (!Array.isArray(t) || t.length !== phi.length) t = phi.map((_, i) => i);
    // Start on Σ (x = 0, x increasing).
    if (Math.abs(phi[0][0]) > 1e-9) {
      const i = phi.findIndex((b, k) => k > 0 && phi[k - 1][0] < 0 && b[0] >= 0);
      if (i < 0) continue;
      const a = phi[i - 1];
      const b = phi[i];
      const s = -a[0] / (b[0] - a[0]);
      const start = a.map((value, j) => (j === 0 ? 0 : value + s * (b[j] - value)));
      phi = [start, ...phi.slice(i)];
      t = [t[i - 1] + s * (t[i] - t[i - 1]), ...t.slice(i)];
    }
    return { t, phi };
  }
  return null;
}
 
/** Crossings v, Tv, T²v, … of a trajectory { t, phi } and the arcs between them. */
function parseTrajectory(trajectory) {
  const { t, phi } = trajectory;                         // phi[i] = [x, y, px, py]
 
  // v = the first sample; Tv, T²v, … = the crossings x: − → + (that is pₓ > 0).
  // The event points at x = 0 are in the data, so this is exact (checked against map/k.json).
  const points = [{ y: phi[0][1], py: phi[0][3], t: t[0], index: 0 }];
  for (let i = 1; i < phi.length; i += 1) {
    const [a, b] = [phi[i - 1], phi[i]];
    if (a[0] < 0 && b[0] >= 0) {
      const s = -a[0] / (b[0] - a[0]);                   // linear interpolation to x = 0
      points.push({
        y: a[1] + s * (b[1] - a[1]),
        py: a[3] + s * (b[3] - a[3]),
        t: t[i - 1] + s * (t[i] - t[i - 1]),
        index: i,
      });
    }
  }
 
  // Cut the trajectory into arcs between consecutive crossings.
  const arcs = [new Float32Array(0)];
  for (let n = 1; n < points.length; n += 1) {
    const xyz = [0, points[n - 1].y, points[n - 1].py];  // start exactly on the section
    for (let i = points[n - 1].index; i < points[n].index; i += 1) {
      if (i === 0) continue;
      xyz.push(phi[i][0], phi[i][1], phi[i][3]);
    }
    xyz.push(0, points[n].y, points[n].py);              // end exactly on the section
    arcs.push(new Float32Array(xyz));
  }
  return { points, arcs };
}
 
// ---- 4. The slide ------------------------------------------------------------------------------
async function initializeReturnMap() {
  // 4a. Find the elements of this slide (ids/classes from slides.qmd).
  const canvas = document.querySelector("#hh-return-map-plot");
  const status = document.querySelector("#hh-return-map-status");
  if (!canvas || !status) return;
  const container = canvas.closest(".hh-viz");
  const labelLayer = container.querySelector(".hh-orbit-labels");
  const legend = container.querySelector(".hh-return-legend");    // clickable legend (4h)
  const slideTexts = [...(container.closest("section")?.querySelectorAll("[data-step]") ?? [])];
 
  // 4b. Data: energy (for the boundary), background map, detail trajectories.
  const manifest = await loadManifest().catch(() => null);
  const E = manifest?.energy ?? 0.1342;
  const needed = [...new Set(SETTINGS.steps.filter(s => s.trajectory).map(s => s.trajectory))];
  const neededPeriodic = [...new Set(SETTINGS.steps.flatMap(periodicIds))];
  const specOf = new Map(SETTINGS.periodic.orbits.map(spec => [spec.id, spec]));
  const unknown = neededPeriodic.filter(id => !specOf.has(id));
  if (unknown.length) throw new Error(`Periodic orbit "${unknown.join(", ")}" is not in SETTINGS.periodic.orbits.`);
  const [maps, details, periodicData] = await Promise.all([
    Promise.all(SETTINGS.colors.map((_, i) => fetchJson(`map/${i + 1}.json`, { optional: true }))),
    Promise.all(needed.map(k => loadDetail(k))),
    Promise.all(neededPeriodic.map(id => loadPeriodic(specOf.get(id), E))),
  ]);
  const detailOf = new Map(needed.map((k, i) => [k, details[i]]));
  const periodicOf = new Map(neededPeriodic.map((id, i) => [id, periodicData[i]]));
  const missing = needed.filter(k => !detailOf.get(k));
  const missingPeriodic = neededPeriodic.filter(id => !periodicOf.get(id)).map(id => specOf.get(id).file);
 
  // 4c. The section plane Σ: a rectangle at x = 0 around the accessible region.
  const cap = buildCapGeometry(0, E, 200);
  const [yLow, yHigh] = cap.interval;
  const pyMax = Math.sqrt(2 * E);                       // largest |p_y| on the section
  const m = SETTINGS.plane.margin;
  const corners = {                                     // (y, p_y) of the rectangle
    topLeft: [yLow - m, pyMax + m], topRight: [yHigh + m, pyMax + m],
    bottomRight: [yHigh + m, -pyMax - m], bottomLeft: [yLow - m, -pyMax - m],
  };
  const rectangle = ["topLeft", "topRight", "bottomRight", "bottomLeft", "topLeft"]
    .flatMap(name => [0, ...corners[name]]);
  const fitPoints = [...cap.outline, ...rectangle];
  for (const detail of detailOf.values()) detail?.arcs.forEach(arc => fitPoints.push(...arc));
  for (const orbit of periodicOf.values()) if (orbit?.curve) fitPoints.push(...orbit.curve);
 
  const camera = { ...SETTINGS.faceCamera };
  const view = createView({
    container,
    canvas,
    axisCanvas: container.querySelector(".hh-axis-overlay"),
    camera,
    fitPoints: new Float32Array(fitPoints),
    insets: insetsFor(container),
  });
 
  const planeGeometry = new THREE.BufferGeometry();
  planeGeometry.setAttribute("position", new THREE.BufferAttribute(new Float32Array(rectangle.slice(0, 12)), 3));
  planeGeometry.setIndex([0, 1, 2, 0, 2, 3]);           // two triangles = one rectangle
  const plane = view.add(new THREE.Mesh(planeGeometry, new THREE.MeshBasicMaterial({
    color: SETTINGS.plane.color, transparent: true, opacity: SETTINGS.plane.opacity,
    side: THREE.DoubleSide, depthWrite: false,
  })));
  plane.renderOrder = 0;
  view.add(createPolyline(new Float32Array(rectangle), view.trackLineMaterial(createLineMaterial({
    color: SETTINGS.plane.edgeColor, linewidth: 1.4, depthMin: 1,
  }))));
  view.add(createPolyline(cap.outline, view.trackLineMaterial(createLineMaterial({
    color: SETTINGS.boundaryColor, linewidth: 1.6, depthMin: 1,
  }))));
 
  // Guide lines in Σ (just in front of the plane), each with an HTML label at one end.
  const guides = [];                                    // { line, label, at: [y, p_y] }
  {
    const g = SETTINGS.guides;
    const x = 0.001;
    const yA = yLow - m;
    const yB = yHigh + m;
    const pA = -pyMax - m;
    const pB = pyMax + m;
    const number = v => (g.values ? ` = ${v.toFixed(2).replace("-", "−")}` : "");
    const specs = [
      { from: [0, pA], to: [0, pB], opacity: g.axisOpacity, text: "y = 0", at: [0, pA] },
      { from: [yA, 0], to: [yB, 0], opacity: g.axisOpacity, text: "p<sub>y</sub> = 0", at: [yB, 0] },
      { from: [yLow, pA], to: [yLow, pB], opacity: g.extentOpacity, text: `y<sub>min</sub>${number(yLow)}`, at: [yLow, pA] },
      { from: [yHigh, pA], to: [yHigh, pB], opacity: g.extentOpacity, text: `y<sub>max</sub>${number(yHigh)}`, at: [yHigh, pA] },
      { from: [yA, pyMax], to: [yB, pyMax], opacity: g.extentOpacity, text: `p<sub>y,max</sub>${number(pyMax)}`, at: [yB, pyMax] },
      { from: [yA, -pyMax], to: [yB, -pyMax], opacity: g.extentOpacity, text: `−p<sub>y,max</sub>`, at: [yB, -pyMax] },
    ];
    for (const spec of specs) {
      const material = view.trackLineMaterial(createLineMaterial({ color: g.color, linewidth: g.width, depthMin: 1 }));
      material.transparent = true;
      material.opacity = spec.opacity;
      const line = view.add(createPolyline(new Float32Array([x, ...spec.from, x, ...spec.to]), material));
      line.renderOrder = 0;
      let label = null;
      if (g.labels) {
        label = document.createElement("span");
        label.innerHTML = spec.text;
        label.style.cssText = "position:absolute;font-size:0.5em;white-space:nowrap;" +
          `color:${g.color};text-shadow:0 0 4px #000,0 0 2px #000;` +
          (spec.at[1] === 0 || spec.at[0] === yB ? "transform:translate(0.4em,-50%);" : "transform:translate(-50%,0.3em);");
        labelLayer.append(label);
      }
      guides.push({ line, label, at: spec.at });
    }
    view.onAfterRender(({ project }) => {
      for (const guide of guides) {
        if (!guide.label || guide.label.hidden) continue;
        const { x: left, y: top } = project(0, ...guide.at);
        guide.label.style.left = `${left}px`;
        guide.label.style.top = `${top}px`;
      }
    });
  }
 
  // The label Σ, an HTML element kept at the top-left corner of the plane (see 4e).
  const planeLabel = document.createElement("span");
  planeLabel.className = "hh-plane-label";
  planeLabel.textContent = SETTINGS.plane.label;
  labelLayer.append(planeLabel);
 
  // 4d. Background: the full Poincaré map of all trajectories (as on slide 4).
  const backgroundMaterials = [];
  maps.forEach((map, i) => {
    if (!map) return;
    const xyz = new Float32Array(map.y.length * 3);
    map.y.forEach((y, j) => xyz.set([0, y, map.py[j]], 3 * j));
    const geometry = new THREE.BufferGeometry();
    geometry.setAttribute("position", new THREE.BufferAttribute(xyz, 3));
    const material = view.trackPointMaterial(createPointMaterial({
      color: SETTINGS.colors[i], size: SETTINGS.backgroundPointSize, offset: 0.002,
    }));
    backgroundMaterials.push(material);
    view.add(new THREE.Points(geometry, material)).renderOrder = 1;
  });
 
  // Arrow labels Tⁿ: HTML elements placed beside the middle of their arrow (see 4e'').
  const arrowLabels = [];                               // { arrow, label }
  function addArrowLabel(arrow, n, color) {
    if (!SETTINGS.arrows.labels || n > SETTINGS.arrows.labelsUpTo) return;
    color = SETTINGS.arrows.labelColor ?? SETTINGS.arrows.color ?? color;
    const label = document.createElement("span");
    label.className = "hh-arrow-label";
    label.innerHTML = powerLabel(n);
    label.style.cssText = `position:absolute;transform:translate(-50%,-50%);font-size:0.62em;` +
      `font-weight:bold;white-space:nowrap;color:${color};text-shadow:0 0 4px #000,0 0 2px #000;`;
    label.hidden = true;
    labelLayer.append(label);
    arrowLabels.push({ arrow, label });
  }
 
  // 4e. Iterates: per trajectory one marker, one label and one arc per iterate.
  const iterates = [];                                  // { k, n, marker, label, arc }
  // "k:n" of iterates whose arc is wanted although n > arcsUpTo (steps with allArcs).
  const wholeArcs = new Set(SETTINGS.steps.filter(s => s.trajectory && s.allArcs)
    .flatMap(s => s.iterates.map(n => `${s.trajectory}:${n}`)));
  for (const [k, detail] of detailOf) {
    if (!detail) continue;
    const color = SETTINGS.colors[k - 1];
    const name = SETTINGS.labelNames[k - 1] ?? String(k);
    detail.points.forEach((point, n) => {
      const geometry = new THREE.BufferGeometry();
      geometry.setAttribute("position", new THREE.BufferAttribute(new Float32Array([0, point.y, point.py]), 3));
      const marker = view.add(new THREE.Points(geometry, view.trackPointMaterial(createPointMaterial({
        color, size: SETTINGS.iterateSize, style: "marker", offset: 0.004,
      }))));
      marker.renderOrder = 4;
      marker.visible = false;
 
      const label = document.createElement("span");
      label.className = "hh-orbit-label";
      label.innerHTML = iterateLabel(n, name);
      label.style.color = color;
      label.hidden = true;
      labelLayer.append(label);
 
      let arc = null;
      if (SETTINGS.showArcs && n > 0 && detail.arcs[n].length >= 6 &&
          (n <= SETTINGS.arcsUpTo || wholeArcs.has(`${k}:${n}`))) {
        arc = view.add(createPolyline(detail.arcs[n], view.trackLineMaterial(createLineMaterial({
          color, linewidth: SETTINGS.arcWidth, depthMin: 0.45,
        }))));
        arc.renderOrder = 3;
        arc.visible = false;
        arc.userData.segments = detail.arcs[n].length / 3 - 1;
      }
      let arrow = null;
      if (SETTINGS.arrows.show && n > 0) {
        arrow = createArrow(view, detail.points[n - 1], point, SETTINGS.arrows.color ?? color);
        if (arrow) { arrow.visible = false; view.add(arrow); addArrowLabel(arrow, n, color); }
      }
      iterates.push({ k, n, point, marker, label, arc, arrow });
    });
  }
 
  // 4e'. Periodic orbits: fixed points v*, Tv*, … (one marker object), labels,
  // the closed orbit curve, and for period > 1 the arrows T: Tᵏv* → Tᵏ⁺¹v*.
  const P = SETTINGS.periodic;
  const periodics = [];                                 // { id, points, marker, labels, curve, arrows }
  for (const [id, orbit] of periodicOf) {
    if (!orbit || !orbit.points.length) continue;
    const spec = specOf.get(id);
    const xyz = new Float32Array(orbit.points.length * 3);
    orbit.points.forEach((p, i) => xyz.set([0, p.y, p.py], 3 * i));
    const geometry = new THREE.BufferGeometry();
    geometry.setAttribute("position", new THREE.BufferAttribute(xyz, 3));
    const marker = view.add(new THREE.Points(geometry, view.trackPointMaterial(createPointMaterial({
      color: spec.color, size: P.pointSize, style: orbit.stable === false ? "hollow" : "marker", offset: 0.005,
    }))));
    marker.renderOrder = 6;
    marker.frustumCulled = false;
    marker.visible = false;
 
    const [name, sub] = spec.label.split(",");             // "A,3" → A with subscript 3
    const labelName = sub ? `${name}<sub>${sub}</sub>` : name;
    const labels = orbit.points.map((point, n) => {
      if (n > 0 && !P.labelAll) return null;
      const label = document.createElement("span");
      label.className = "hh-orbit-label";
      label.innerHTML = iterateLabel(n, labelName, "v*");
      label.style.color = spec.color;
      label.hidden = true;
      labelLayer.append(label);
      return { label, point };
    }).filter(Boolean);
 
    let curve = null;
    if (orbit.curve && orbit.curve.length >= 6) {
      curve = view.add(createPolyline(orbit.curve, view.trackLineMaterial(createLineMaterial({
        color: spec.color, linewidth: P.lineWidth, depthMin: 0.45,
      }))));
      curve.renderOrder = 3;
      curve.visible = false;
      curve.userData.segments = orbit.curve.length / 3 - 1;
    }
    const arrows = [];
    const n = orbit.points.length;
    if (SETTINGS.arrows.show && n > 1) {
      for (let k = 0; k < n; k += 1) {
        const arrow = createArrow(view, orbit.points[k], orbit.points[(k + 1) % n], SETTINGS.arrows.color ?? spec.color);
        if (arrow) { arrow.visible = false; view.add(arrow); arrows.push(arrow); addArrowLabel(arrow, k + 1, spec.color); }
      }
    }
    periodics.push({ id, spec, orbit, marker, labels, curve, arrows, pending: false });
  }
 
  // Arrowheads keep their screen size: re-layout the arrows when the scale changes.
  let arrowScale = 0;
  view.onBeforeRender(({ scale }) => {
    if (Math.abs(scale - arrowScale) <= 0.01 * arrowScale) return;
    arrowScale = scale;
    for (const it of iterates) it.arrow?.userData.layout(scale);
    for (const pr of periodics) for (const arrow of pr.arrows) arrow.userData.layout(scale);
  });
 
  // HTML labels follow their 3D points after every frame.
  view.onAfterRender(({ project }) => {
    // 4e''. Arrow labels: beside the arrow's middle, on the side facing up on screen.
    for (const { arrow, label } of arrowLabels) {
      label.hidden = !arrow.visible;
      if (label.hidden) continue;
      const [start, tip] = arrow.userData.ends;
      const a = project(0, ...start);
      const b = project(0, ...tip);
      const length = Math.hypot(b.x - a.x, b.y - a.y) || 1;
      let [nx, ny] = [-(b.y - a.y) / length, (b.x - a.x) / length];
      if (ny > 0) [nx, ny] = [-nx, -ny];
      const d = SETTINGS.arrows.labelOffset;
      label.style.left = `${(a.x + b.x) / 2 + d * nx}px`;
      label.style.top = `${(a.y + b.y) / 2 + d * ny}px`;
    }
    const corner = project(0, ...corners.topLeft);
    planeLabel.style.left = `${corner.x}px`;
    planeLabel.style.top = `${corner.y}px`;
    for (const it of iterates) {
      if (it.label.hidden) continue;
      const { x, y } = project(0, it.point.y, it.point.py);
      it.label.style.left = `${x}px`;
      it.label.style.top = `${y}px`;
    }
    for (const pr of periodics) {
      for (const { label, point } of pr.labels) {
        if (label.hidden) continue;
        const { x, y } = project(0, point.y, point.py);
        label.style.left = `${x}px`;
        label.style.top = `${y}px`;
      }
    }
  });
 
  // 4f. Applying a step count: everything up to step `count` is visible.
  let shownSteps = -1;
  let cancelCamera = null;
  const cancelArcs = new Set();
 
  function moveCamera(target, duration) {
    cancelCamera?.();
    const start = { ...camera };
    cancelCamera = animate(duration, eased => {
      for (const key of ["azimuth", "elevation", "zoom"]) {
        camera[key] = start[key] + (target[key] - start[key]) * eased;
      }
      view.invalidate();
    });
  }
 
  // Two independent questions decide whether something is drawn:
  //   revealed – has the presenter clicked far enough?          (the steps, 4g)
  //   switched – is it switched on in the legend?               (the legend, 4h)
  // refresh() combines both. While an arc is being drawn, its point, label and arrow
  // wait for it (it.pending).
  const revealed = new Set();                           // "k:n" of revealed iterates
  const revealedPeriodic = new Set();                   // ids of revealed periodic orbits
  const switched = { arcs: true, arrows: true, guides: SETTINGS.guides.show, periodic: true, periodicArcs: true };
 
  function refresh() {
    for (const it of iterates) {
      const on = revealed.has(`${it.k}:${it.n}`);
      it.marker.visible = on && !it.pending;
      it.label.hidden = !(SETTINGS.markerLabels && on && !it.pending);
      if (it.arrow) it.arrow.visible = on && !it.pending && switched.arrows;
      if (it.arc) it.arc.visible = on && switched.arcs;
    }
    for (const pr of periodics) {
      const on = revealedPeriodic.has(pr.id) && switched.periodic;
      pr.marker.visible = on && !pr.pending;
      for (const { label } of pr.labels) label.hidden = !(SETTINGS.markerLabels && on && !pr.pending);
      for (const arrow of pr.arrows) arrow.visible = on && !pr.pending && switched.arrows;
      if (pr.curve) pr.curve.visible = on && switched.periodicArcs;
    }
    for (const guide of guides) {
      guide.line.visible = switched.guides;
      if (guide.label) guide.label.hidden = !switched.guides;
    }
    view.invalidate();
  }
 
  // Draws `line` (default: the arc of iterate `it`) over `duration`; it.pending until done.
  function drawArc(it, line = it.arc, duration = SETTINGS.arcDrawMs) {
    const total = line.userData.segments;
    line.geometry.instanceCount = 0;
    it.pending = true;
    const cancel = animate(duration, (_, linear) => {
      line.geometry.instanceCount = Math.max(1, Math.round(linear * total));
      view.invalidate();
    }, () => {
      cancelArcs.delete(cancel);
      it.pending = false;
      refresh();
    });
    cancelArcs.add(cancel);
  }
 
  // The steps of the newest trajectory or periodic orbit: walking back from the last
  // step, collect steps that show the same one; stop at the first different one.
  // Steps without a trajectory/orbit (rotate) are skipped.
  function currentRun(active) {
    const keyOf = step => (step.trajectory ? `t:${step.trajectory}`
      : step.periodic != null ? `p:${periodicIds(step).join(",")}` : null);
    const run = [];
    let key = null;
    for (let i = active.length - 1; i >= 0; i -= 1) {
      const k = keyOf(active[i]);
      if (k === null) continue;
      if (key !== null && k !== key) break;
      key = k;
      run.push(active[i]);
    }
    return run;
  }

  function applySteps(count, { animated = true } = {}) {
    const forward = count > shownSteps;
    const newest = forward ? SETTINGS.steps[count - 1] : null;
    shownSteps = count;
    for (const cancel of cancelArcs) cancel();
    cancelArcs.clear();
 
    const active = SETTINGS.steps.slice(0, count);
    const rotated = active.some(step => step.rotate);
    const current = currentRun(active);                 // only the newest trajectory / orbit
    revealed.clear();
    for (const step of current) {
      if (step.trajectory) for (const n of step.iterates) revealed.add(`${step.trajectory}:${n}`);
    }
    for (const it of iterates) {
      it.pending = false;
      if (it.arc) it.arc.geometry.instanceCount = it.arc.userData.segments;   // fully drawn
      const isNew = animated && forward && newest?.trajectory === it.k && newest.iterates.includes(it.n);
      // Animate the arc only if it will be seen (arcs switched on in the legend);
      // allArcs steps show the whole trajectory at once.
      if (isNew && it.arc && switched.arcs && !newest.allArcs) drawArc(it);
    }
    revealedPeriodic.clear();
    for (const step of current) for (const id of periodicIds(step)) revealedPeriodic.add(id);
    const newPeriodic = animated && forward && newest ? periodicIds(newest) : [];
    for (const pr of periodics) {
      pr.pending = false;
      if (pr.curve) pr.curve.geometry.instanceCount = pr.curve.userData.segments;
      if (pr.curve && switched.periodic && switched.periodicArcs && newPeriodic.includes(pr.id)) {
        drawArc(pr, pr.curve, P.drawMs);
      }
    }
    refresh();
    // Text marked  ::: {.hh-step data-step=3}  in slides.qmd appears from that step on.
    for (const element of slideTexts) {
      element.classList.toggle("hh-step-hidden", count < Number(element.dataset.step));
    }
    for (const material of backgroundMaterials) {
      material.uniforms.uBrightness.value = rotated ? SETTINGS.backgroundDimmed : 1;
    }
    moveCamera(rotated ? SETTINGS.tiltCamera : SETTINGS.faceCamera, animated ? SETTINGS.rotateMs : 0);
 
    const last = active.at(-1);
    const describePeriodic = id => {
      const pr = periodics.find(p => p.id === id);
      if (!pr) return `${id} (no data)`;
      const { orbit } = pr;
      const kind = orbit.stable === null ? "" : orbit.stable ? ", elliptic" : ", hyperbolic";
      return `periodic orbit ${pr.spec.label.replace(",", "")} (period ${orbit.points.length}` +
        `${orbit.T !== null ? `, T = ${orbit.T.toFixed(3)}` : ""}${kind})`;
    };
    const what = !last ? "the Poincaré map" : last.rotate ? "the section in 3D"
      : last.periodic != null ? periodicIds(last).map(describePeriodic).join(", ")
      : last.iterates.map(n => iterateLabel(n, SETTINGS.labelNames[last.trajectory - 1])).join(", ");
    status.innerHTML = `Step ${count} / ${SETTINGS.steps.length}: ${what}. Next step: → or click. ` +
      "Drag to rotate; legend buttons show or hide arcs and arrows." +
      (missing.length ? ` (No detail data for trajectory ${missing.join(", ")}.)` : "") +
      (missingPeriodic.length ? ` (Missing: periodicABC/${missingPeriodic.join(", ")}.)` : "");
  }
 
  // 4h. Clickable legend: two buttons, each switching one layer on/off independently.
  // Each button toggles one entry of `switched` and calls refresh().
  if (false) {
    const addButton = (html, title, key) => {
      const button = document.createElement("button");
      button.type = "button";
      button.className = "hh-legend-toggle";
      button.innerHTML = html;
      button.title = title;
      button.setAttribute("aria-pressed", String(switched[key]));
      button.addEventListener("click", () => {
        switched[key] = !switched[key];
        button.setAttribute("aria-pressed", String(switched[key]));
        button.blur();                                  // keep the arrow keys for reveal.js
        refresh();
      });
      legend.append(button);
    };
    if (iterates.some(it => it.arc)) {
      addButton(`<i class="hh-legend-line" style="background: ${SETTINGS.boundaryColor}"></i>Trajectory arcs`,
        "Show/hide the 3D trajectory between the crossings", "arcs");
    }
    if (iterates.some(it => it.arrow)) {
      addButton("→ Arrows T", "Show/hide the arrows Tⁿ⁻¹v → Tⁿv in the plane", "arrows");
    }
    if (periodics.length) {
      addButton(`<i class="hh-legend-swatch" style="background: currentColor"></i>Periodic orbits`,
        "Show/hide the periodic orbits (● elliptic, ○ hyperbolic)", "periodic");
    }
    if (periodics.some(pr => pr.curve)) {
      addButton(`<i class="hh-legend-line" style="background: currentColor"></i>Periodic-orbit arcs`,
        "Show/hide the closed phase-space trajectories of the periodic orbits", "periodicArcs");
    }
    addButton(`<i class="hh-legend-line" style="background: ${SETTINGS.guides.color}"></i>Grid lines`,
      "Show/hide y = 0, p_y = 0 and the extent of the boundary", "guides");
  }
 
  // 4g. One invisible reveal.js fragment per step: the presenter's clicks drive the slide.
  const fragments = SETTINGS.steps.map((_, i) => {
    const span = document.createElement("span");
    span.className = "fragment hh-return-step";
    span.dataset.fragmentIndex = String(i);
    container.append(span);
    return span;
  });
  const countVisible = () => fragments.filter(f => f.classList.contains("visible")).length;
  const reveal = await whenReveal();
  if (reveal) {
    reveal.sync();                                       // let reveal.js see the new fragments
    const onFragment = event => {
      if (fragments.includes(event.fragment)) applySteps(countVisible());
    };
    reveal.on("fragmentshown", onFragment);
    reveal.on("fragmenthidden", onFragment);
  }
 
  attachRotation(view, canvas, P_Y_UP);
  canvas.addEventListener("wheel", event => {
    event.preventDefault();
    camera.zoom = Math.min(50, Math.max(0.5, camera.zoom * Math.exp(-event.deltaY * 0.001)));
    view.invalidate();
  }, { passive: false });
 
  onSlide(canvas, {
    onEnter: () => {
      view.setActive(true);
      applySteps(countVisible(), { animated: false });
    },
    onLeave: () => view.setActive(false),
  });
}
 
initializeReturnMap().catch(error => {
  console.error(error);
  const status = document.querySelector("#hh-return-map-status");
  if (status) status.textContent = error.message;
});