// =====================================================================================
// Slide 0 – the harmonic potential, switchable to Hénon–Heiles
//
//   V(x, y) = ½(x² + y²) + λ (x²y − y³/3)          (Hénon–Heiles: λ = 1)
//             └ harmonic ┘   └─ coupling ─┘
//
// What this slide shows:
//   • the potential as a 3D surface (height = V), coloured by height
//   • contour lines V = const, the escape level V = 1/6 and the three saddle points
//   • an "energy level" E: the potential filled with water up to height E.
//     The water surface is the region the particle can reach (V ≤ E).
//     Above E = 1/6 the water spills out through the three channels.
//   • key C (or the button): switch between the harmonic and Hénon–Heiles potentials
//
// How this file uses the shared code (see ADDING_A_SLIDE.md):
//   hh-scene.js  → createView (WebGL canvas + camera + render loop), attachRotation,
//                  onSlide (start/stop with reveal.js), registerSlideKey, animate,
//                  line and point materials
//   hh-energy.js → not needed here: this slide computes V itself, because it also
//                  needs the coupling strength λ.
// =====================================================================================

import {
  THREE, animate, attachRotation, clamp, createLineMaterial, createPointMaterial,
  createPolyline, createView, insetsFor, loadManifest, onSlide, registerSlideKey,
} from "./hh-scene.js";

// ---- 1. Settings: everything you might want to tune ------------------------------------
const SETTINGS = {
  radius: 1.05,            // the surface is drawn on a disc r ≤ radius around the origin
  heightScale: 3,          // world height = heightScale · V (V is small; this makes it visible)
  topCut: 0.30,            // the surface is cut off above V = topCut
  contourLevels: [0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.14],
  showEscapeContour: true, // contour at the saddle energy (V = 1/6 for λ = 1)
  energyRange: [0.005, 0.25],
  defaultEnergy: 0.1342,   // replaced by the energy from manifest.json if available
  // Negative elevation = looking from slightly above, with V pointing up on screen.
  defaultCamera: { azimuth: 0.0, elevation: -0.55, zoom: 1 },
  couplingAnimationMs: 1200,
  colors: {
    contour: "#c9d3e3",
    escape: "#e07a7a",
    water: "#3f86c6",
    waterEdge: "#dff1ff",
    saddle: "#e07a7a",
    minimum: "#ffffff",
  },
  // Colour ramp for the surface: low V → high V (positions are fractions of topCut).
  surfaceRamp: [
    [0.00, "#1b2a4a"],
    [0.25, "#24577a"],
    [0.50, "#2f8f83"],
    [0.75, "#a3b85a"],
    [1.00, "#e8c97d"],
  ],
};

// ---- 2. Physics (pure functions, easy to test) -----------------------------------------
// In polar coordinates x = r cos θ, y = r sin θ the potential is
//   V(r, θ) = ½ r² + λ r³ sin(3θ) / 3       (threefold symmetry!)
function potential(x, y, coupling) {
  return 0.5 * (x * x + y * y) + coupling * (x * x * y - (y * y * y) / 3);
}

/** Saddle energy: the potential barrier the particle has to overcome to escape. */
function escapeEnergy(coupling) {
  return coupling > 0 ? 1 / (6 * coupling * coupling) : Infinity;
}

/** The three saddle points (x, y). For λ = 1: (0, 1) and (±√3/2, −1/2). */
function saddlePoints(coupling) {
  if (coupling <= 0) return [];
  const r = 1 / coupling;
  return [Math.PI / 2, Math.PI / 2 + (2 * Math.PI) / 3, Math.PI / 2 + (4 * Math.PI) / 3]
    .map(angle => [r * Math.cos(angle), r * Math.sin(angle)]);
}

/**
 * Distance from the origin, along the ray with angle θ, where V first reaches `level`.
 * Returns `limit` if V stays below the level up to that distance (e.g. in a channel).
 */
function levelRadius(theta, level, coupling, limit) {
  const along = r => potential(r * Math.cos(theta), r * Math.sin(theta), coupling) - level;
  if (along(limit) < 0) {
    // Below the level at the rim: either there is no crossing at all, or V rises above
    // the level and falls back (channel). Look for the first crossing on a coarse grid.
    let previous = 0;
    for (let k = 1; k <= 64; k += 1) {
      const r = (limit * k) / 64;
      if (along(r) >= 0) return bisect(along, previous, r);
      previous = r;
    }
    return limit;
  }
  return bisect(along, 0, limit);
}

function bisect(fn, low, high) {
  for (let i = 0; i < 50; i += 1) {
    const middle = (low + high) / 2;
    if (fn(middle) < 0) low = middle; else high = middle;
  }
  return (low + high) / 2;
}

/**
 * A point on the surface, moved a tiny distance `lift` along the surface normal.
 * Lines drawn exactly on the surface would flicker ("z-fighting"); lifting them
 * straight up is not enough on the steep walls, so we lift along the normal.
 * The normal of the height field z = h·V(x, y) is (−h·∂V/∂x, −h·∂V/∂y, 1).
 */
function liftedPoint(x, y, coupling, lift) {
  const h = SETTINGS.heightScale;
  const nx = -h * (x + 2 * coupling * x * y);               // −h ∂V/∂x
  const ny = -h * (y + coupling * (x * x - y * y));         // −h ∂V/∂y
  const length = Math.hypot(nx, ny, 1);
  return [x + (lift * nx) / length, y + (lift * ny) / length,
    h * potential(x, y, coupling) + lift / length];
}

/** Closed contour V = level as world points (x, y, height), or null if it is not closed. */
function contourPoints(level, coupling, lift = 0.006) {
  const steps = 360;
  const points = new Float32Array((steps + 1) * 3);
  for (let k = 0; k <= steps; k += 1) {
    const theta = (2 * Math.PI * k) / steps;
    const r = levelRadius(theta, level, coupling, SETTINGS.radius);
    if (r >= SETTINGS.radius - 1e-9) return null;           // contour leaves the disc
    points.set(liftedPoint(r * Math.cos(theta), r * Math.sin(theta), coupling, lift), 3 * k);
  }
  return points;
}

// ---- 3. Small helpers ---------------------------------------------------------------------
function rampColor(fraction, target) {
  const ramp = SETTINGS.surfaceRamp;
  const f = clamp(fraction, 0, 1);
  for (let i = 1; i < ramp.length; i += 1) {
    if (f <= ramp[i][0]) {
      const t = (f - ramp[i - 1][0]) / (ramp[i][0] - ramp[i - 1][0]);
      return target.copy(new THREE.Color(ramp[i - 1][1])).lerp(new THREE.Color(ramp[i][1]), t);
    }
  }
  return target.set(ramp.at(-1)[1]);
}

// ---- 4. The slide ---------------------------------------------------------------------------
async function initializePotentialSlide() {
  // 4a. Find the HTML elements of this slide (defined in slides.qmd).
  const canvas = document.querySelector("#hh-potential-plot");
  if (!canvas) return;                                     // slide not in this document
  const container = canvas.closest(".hh-viz");
  const slider = document.querySelector("#hh-potential-energy");
  const energyLabel = document.querySelector("#hh-potential-energy-value");
  const status = document.querySelector("#hh-potential-status");
  const couplingButton = container.querySelector(".hh-toggle-coupling");

  // 4b. State of the slide.
  let coupling = 0;          // λ: start with the harmonic potential
  let energy = SETTINGS.defaultEnergy;
  try {
    energy = (await loadManifest()).energy ?? energy;       // same E as the trajectories
  } catch { /* no data needed for this slide – keep the default */ }

  // 4c. Surface mesh on a polar grid (rings × spokes). Heights are filled in later.
  const RINGS = 70;
  const SPOKES = 240;
  const vertexCount = 1 + RINGS * SPOKES;
  const positions = new Float32Array(vertexCount * 3);
  const colors = new Float32Array(vertexCount * 3);
  const indices = [];
  const ringStart = ring => 1 + (ring - 1) * SPOKES;
  for (let s = 0; s < SPOKES; s += 1) {                    // centre fan
    indices.push(0, ringStart(1) + s, ringStart(1) + ((s + 1) % SPOKES));
  }
  for (let ring = 1; ring < RINGS; ring += 1) {            // quads between rings
    for (let s = 0; s < SPOKES; s += 1) {
      const a = ringStart(ring) + s;
      const b = ringStart(ring) + ((s + 1) % SPOKES);
      const c = ringStart(ring + 1) + s;
      const d = ringStart(ring + 1) + ((s + 1) % SPOKES);
      indices.push(a, c, b, b, c, d);
    }
  }
  const surfaceGeometry = new THREE.BufferGeometry();
  surfaceGeometry.setAttribute("position", new THREE.BufferAttribute(positions, 3));
  surfaceGeometry.setAttribute("color", new THREE.BufferAttribute(colors, 3));
  surfaceGeometry.setIndex(indices);

  function updateSurface() {
    const color = new THREE.Color();
    for (let v = 0; v < vertexCount; v += 1) {
      let x = 0;
      let y = 0;
      if (v > 0) {
        const ring = Math.floor((v - 1) / SPOKES) + 1;
        const theta = (2 * Math.PI * ((v - 1) % SPOKES)) / SPOKES;
        const r = (SETTINGS.radius * ring) / RINGS;
        x = r * Math.cos(theta);
        y = r * Math.sin(theta);
      }
      const value = potential(x, y, coupling);
      positions.set([x, y, value * SETTINGS.heightScale], 3 * v);
      rampColor(value / SETTINGS.topCut, color);
      colors.set([color.r, color.g, color.b], 3 * v);
    }
    surfaceGeometry.attributes.position.needsUpdate = true;
    surfaceGeometry.attributes.color.needsUpdate = true;
    surfaceGeometry.computeVertexNormals();
  }
  updateSurface();

  // Points used to fit the camera: the surface, cut at the top (computed for λ = 1).
  const fitPoints = new Float32Array(positions.length);
  for (let i = 0; i < positions.length; i += 3) {
    fitPoints.set([positions[i], positions[i + 1],
      Math.min(positions[i + 2], SETTINGS.topCut * SETTINGS.heightScale)], i);
  }

  // 4d. The view: canvas + camera + lights + render-on-demand (from hh-scene.js).
  const camera = { ...SETTINGS.defaultCamera };
  const view = createView({
    container,
    canvas,
    axisCanvas: container.querySelector(".hh-axis-overlay"),
    axisLabels: { x: "x", y: "y", z: "V" },
    camera,
    fitPoints,
    insets: insetsFor(container),                            // right of the text box, above the controls
  });

  // Cut the surface off above V = topCut with a clipping plane (keeps z ≤ top).
  const topPlane = new THREE.Plane(new THREE.Vector3(0, 0, -1), SETTINGS.topCut * SETTINGS.heightScale);
  const surface = view.add(new THREE.Mesh(surfaceGeometry, new THREE.MeshStandardMaterial({
    vertexColors: true,
    side: THREE.DoubleSide,
    roughness: 0.75,
    metalness: 0,
    clippingPlanes: [topPlane],
    polygonOffset: true,             // pushes the surface back a tiny constant amount, so the
    polygonOffsetFactor: 0,          // contour lines on it are not hidden. (A slope-dependent
    polygonOffsetUnits: 2,           // factor would let lines shine through steep walls.)
  })));

  // 4e. Contour lines (rebuilt when λ changes).
  const contourMaterial = view.trackLineMaterial(createLineMaterial({
    color: SETTINGS.colors.contour, linewidth: 1.1, depthMin: 0.55,
  }));
  const escapeMaterial = view.trackLineMaterial(createLineMaterial({
    color: SETTINGS.colors.escape, linewidth: 2, depthMin: 0.6,
  }));
  let contourLines = [];
  function updateContours() {
    for (const line of contourLines) { view.scene.remove(line); line.geometry.dispose(); }
    contourLines = [];
    const escape = escapeEnergy(coupling);
    const levels = SETTINGS.contourLevels.filter(level => level < escape);
    for (const level of levels) {
      const points = contourPoints(level, coupling);
      if (points) contourLines.push(view.add(createPolyline(points, contourMaterial)));
    }
    if (SETTINGS.showEscapeContour && Number.isFinite(escape)) {
      const points = contourPoints(escape - 1e-6, coupling);
      if (points) contourLines.push(view.add(createPolyline(points, escapeMaterial)));
    }
  }

  // 4f. Saddle points and the minimum (round markers from hh-scene.js).
  function makeMarkers(color, size) {
    const geometry = new THREE.BufferGeometry();
    geometry.setAttribute("position", new THREE.BufferAttribute(new Float32Array(9), 3));
    const material = view.trackPointMaterial(createPointMaterial({ color, size, style: "marker" }));
    const points = view.add(new THREE.Points(geometry, material));
    points.frustumCulled = false;
    points.renderOrder = 5;
    return points;
  }
  const saddles = makeMarkers(SETTINGS.colors.saddle, 12);
  const minimum = makeMarkers(SETTINGS.colors.minimum, 10);
  minimum.geometry.setDrawRange(0, 1);                    // origin (0, 0, 0)
  function updateSaddles() {
    const visible = saddlePoints(coupling)
      .filter(([x, y]) => Math.hypot(x, y) <= SETTINGS.radius);
    const array = saddles.geometry.attributes.position.array;
    visible.forEach(([x, y], k) => array.set([x, y, escapeEnergy(coupling) * SETTINGS.heightScale + 0.01], 3 * k));
    saddles.geometry.attributes.position.needsUpdate = true;
    saddles.geometry.setDrawRange(0, visible.length);
  }

  // 4g. The "water": flat surface at height E over the region V ≤ E (a fan from 0).
  const WATER_STEPS = 360;
  const waterPositions = new Float32Array((WATER_STEPS + 2) * 3);
  const waterIndices = [];
  for (let k = 1; k <= WATER_STEPS; k += 1) waterIndices.push(0, k, k + 1);
  const waterGeometry = new THREE.BufferGeometry();
  waterGeometry.setAttribute("position", new THREE.BufferAttribute(waterPositions, 3));
  waterGeometry.setIndex(waterIndices);
  const water = view.add(new THREE.Mesh(waterGeometry, new THREE.MeshStandardMaterial({
    color: SETTINGS.colors.water, roughness: 0.35, metalness: 0.1, side: THREE.DoubleSide,
  })));
  water.frustumCulled = false;
  const waterEdgeMaterial = view.trackLineMaterial(createLineMaterial({
    color: SETTINGS.colors.waterEdge, linewidth: 1.8, depthMin: 0.7,
  }));
  const waterEdge = view.add(createPolyline(new Float32Array(6), waterEdgeMaterial));

  function updateWater() {
    const height = energy * SETTINGS.heightScale;
    waterPositions.set([0, 0, height], 0);
    const edge = new Float32Array((WATER_STEPS + 1) * 3);
    for (let k = 0; k <= WATER_STEPS; k += 1) {
      const theta = (2 * Math.PI * k) / WATER_STEPS;
      const r = levelRadius(theta, energy, coupling, SETTINGS.radius);
      const point = [r * Math.cos(theta), r * Math.sin(theta), height];
      waterPositions.set(point, 3 * (k + 1));
      edge.set([point[0], point[1], height + 0.003], 3 * k);
    }
    waterGeometry.attributes.position.needsUpdate = true;
    waterGeometry.computeVertexNormals();
    waterGeometry.computeBoundingSphere();
    waterEdge.setPositions(edge);
  }

  // 4h. Text on the slide.
  function updateLabels() {
    const escape = escapeEnergy(coupling);
    energyLabel.textContent = `E = ${energy.toFixed(3)}`;
    const regime = !Number.isFinite(escape) || energy < escape
      ? "bounded motion (V ≤ E is closed)"
      : "E above the saddles: the particle can escape";
    status.textContent =
      `λ = ${coupling.toFixed(2)} · escape energy ${Number.isFinite(escape) ? escape.toFixed(3) : "∞"} · ${regime}. ` +
      "Drag to rotate · C: switch potential.";
    canvas.setAttribute("aria-label",
      `The ${coupling > 0.5 ? "Hénon–Heiles" : "harmonic"} potential as a 3D surface`);
    if (couplingButton) {
      const henonHeiles = coupling > 0.5;
      couplingButton.textContent = `Show ${henonHeiles ? "harmonic" : "Hénon–Heiles"} potential (C)`;
      couplingButton.setAttribute("aria-pressed", String(henonHeiles));
    }
  }

  function refreshAll() {
    updateSurface();
    updateContours();
    updateSaddles();
    updateWater();
    updateLabels();
    view.invalidate();                                     // ask for one new frame
  }

  // 4i. Controls.
  slider.min = String(SETTINGS.energyRange[0]);
  slider.max = String(SETTINGS.energyRange[1]);
  slider.step = "0.001";
  slider.value = String(energy);
  slider.addEventListener("input", () => {
    energy = Number(slider.value);
    updateWater();
    updateLabels();
    view.invalidate();
  });

  attachRotation(view, canvas, { minElevation: -1.45, maxElevation: 0 });

  let cancelCoupling = null;
  function toggleCoupling() {
    const from = coupling;
    const to = coupling > 0.5 ? 0 : 1;
    cancelCoupling?.();
    cancelCoupling = animate(SETTINGS.couplingAnimationMs, eased => {
      coupling = from + (to - from) * eased;
      refreshAll();
    });
  }
  couplingButton?.addEventListener("click", toggleCoupling);
  registerSlideKey(canvas, { keyCode: 67, key: "C", description: "Switch between harmonic and Hénon–Heiles potentials" },
    toggleCoupling);

  if (new URLSearchParams(window.location.search).has("debug")) {
    // Debug helper: __hhPotentialCamera(azimuth, elevation) in the browser console.
    window.__hhPotentialCamera = (azimuth, elevation) => {
      Object.assign(camera, { azimuth, elevation });
      view.invalidate();
    };
  }

  // 4j. Start/stop rendering when the slide is shown/left (reveal.js).
  onSlide(canvas, {
    onEnter: () => view.setActive(true),
    onLeave: () => view.setActive(false),
  });

  refreshAll();
}

initializePotentialSlide().catch(error => {
  console.error(error);
  const status = document.querySelector("#hh-potential-status");
  if (status) status.textContent = error.message;
});