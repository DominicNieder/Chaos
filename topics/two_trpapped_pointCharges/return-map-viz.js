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
  createView, insetsFor, loadManifest, onSlide, whenReveal,
} from "./hh-scene.js";
import { buildCapGeometry } from "./hh-energy.js";
 
// ---- 1. Settings ---------------------------------------------------------------------
const SETTINGS = {
  // One entry per click. { rotate: true } tilts the view into 3D.
  // { trajectory: k, iterates: [...] } reveals iterates of trajectory k (0 = v, 1 = Tv, …).
  // Several iterates in one entry appear together. Remove lines you do not want.
  steps: [
    { rotate: true },
    { trajectory: 1, iterates: [0] },          // v_Ch
    { trajectory: 1, iterates: [1] },          // T v_Ch
    { trajectory: 1, iterates: [2] },          // T² v_Ch
    { trajectory: 1, iterates: [3] },          // T³ v_Ch
    { trajectory: 1, iterates: [4] },          // T⁴ v_Ch
    { trajectory: 2, iterates: [0, 1, 2, 3, 4] },
    { trajectory: 3, iterates: [0, 1, 2, 3, 4] },
    { trajectory: 6, iterates: [0, 1, 2, 3, 4] },
  ],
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
    color: null,             // null = colour of the trajectory
    width: 2.4,              // CSS px
    headLength: 14,          // largest head length in screen px – the same at any zoom
    headWidth: 10,           // head width belonging to that length (keeps the shape)
    headFraction: 0.25,      // head ≤ this fraction of the arrow → short arrows, small heads
    gap: 0.004,              // space left free around the points
  },
  showArcs: true,            // the 3D trajectory arc Tⁿ⁻¹v → Tⁿv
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
function iterateLabel(n, name) {
  const power = n === 0 ? "" : n === 1 ? "T" : `T<sup>${n}</sup>`;
  return `${power}v<sub>${name}</sub>`;
}
 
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
  const [maps, details] = await Promise.all([
    Promise.all(SETTINGS.colors.map((_, i) => fetchJson(`map/${i + 1}.json`, { optional: true }))),
    Promise.all(needed.map(k => loadDetail(k))),
  ]);
  const detailOf = new Map(needed.map((k, i) => [k, details[i]]));
  const missing = needed.filter(k => !detailOf.get(k));
 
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
 
  // 4e. Iterates: per trajectory one marker, one label and one arc per iterate.
  const iterates = [];                                  // { k, n, marker, label, arc }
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
      if (SETTINGS.showArcs && n > 0 && detail.arcs[n].length >= 6) {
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
        if (arrow) { arrow.visible = false; view.add(arrow); }
      }
      iterates.push({ k, n, point, marker, label, arc, arrow });
    });
  }
 
  // Arrowheads keep their screen size: re-layout the arrows when the scale changes.
  let arrowScale = 0;
  view.onBeforeRender(({ scale }) => {
    if (Math.abs(scale - arrowScale) <= 0.01 * arrowScale) return;
    arrowScale = scale;
    for (const it of iterates) it.arrow?.userData.layout(scale);
  });
 
  // HTML labels follow their 3D points after every frame.
  view.onAfterRender(({ project }) => {
    const corner = project(0, ...corners.topLeft);
    planeLabel.style.left = `${corner.x}px`;
    planeLabel.style.top = `${corner.y}px`;
    for (const it of iterates) {
      if (it.label.hidden) continue;
      const { x, y } = project(0, it.point.y, it.point.py);
      it.label.style.left = `${x}px`;
      it.label.style.top = `${y}px`;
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
  const switched = { arcs: true, arrows: true, guides: SETTINGS.guides.show };
 
  function refresh() {
    for (const it of iterates) {
      const on = revealed.has(`${it.k}:${it.n}`);
      it.marker.visible = on && !it.pending;
      it.label.hidden = !(on && !it.pending);
      if (it.arrow) it.arrow.visible = on && !it.pending && switched.arrows;
      if (it.arc) it.arc.visible = on && switched.arcs;
    }
    for (const guide of guides) {
      guide.line.visible = switched.guides;
      if (guide.label) guide.label.hidden = !switched.guides;
    }
    view.invalidate();
  }
 
  function drawArc(it) {
    const total = it.arc.userData.segments;
    it.arc.geometry.instanceCount = 0;
    it.pending = true;
    const cancel = animate(SETTINGS.arcDrawMs, (_, linear) => {
      it.arc.geometry.instanceCount = Math.max(1, Math.round(linear * total));
      view.invalidate();
    }, () => {
      cancelArcs.delete(cancel);
      it.pending = false;
      refresh();
    });
    cancelArcs.add(cancel);
  }
 
  function applySteps(count, { animated = true } = {}) {
    const forward = count > shownSteps;
    const newest = forward ? SETTINGS.steps[count - 1] : null;
    shownSteps = count;
    for (const cancel of cancelArcs) cancel();
    cancelArcs.clear();
 
    const active = SETTINGS.steps.slice(0, count);
    const rotated = active.some(step => step.rotate);
    revealed.clear();
    for (const step of active) {
      if (step.trajectory) for (const n of step.iterates) revealed.add(`${step.trajectory}:${n}`);
    }
    for (const it of iterates) {
      it.pending = false;
      if (it.arc) it.arc.geometry.instanceCount = it.arc.userData.segments;   // fully drawn
      const isNew = animated && forward && newest?.trajectory === it.k && newest.iterates.includes(it.n);
      // Animate the arc only if it will be seen (arcs switched on in the legend).
      if (isNew && it.arc && switched.arcs) drawArc(it);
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
    const what = !last ? "the Poincaré map" : last.rotate ? "the section in 3D"
      : last.iterates.map(n => iterateLabel(n, SETTINGS.labelNames[last.trajectory - 1])).join(", ");
    status.innerHTML = `Step ${count} / ${SETTINGS.steps.length}: ${what}. Next step: → or click. ` +
      "Drag to rotate; legend buttons show or hide arcs and arrows." +
      (missing.length ? ` (No detail data for trajectory ${missing.join(", ")}.)` : "");
  }
 
  // 4h. Clickable legend: two buttons, each switching one layer on/off independently.
  // Each button toggles one entry of `switched` and calls refresh().
  if (legend) {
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
 
  attachRotation(view, canvas, { minElevation: -Math.PI / 2, maxElevation: Math.PI / 2 });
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