// =====================================================================================
// Slide "A sticky trajectory" (two confined point charges).
//
// Two panels on one 2D canvas, driven by one timeline:
//   left : configuration space (x_L, x_R) – the square of the two boxes, EQUAL axis scaling
//   right: surface of section (x_R, p_R) at the wall x_L = ∂ℬ(1R): grey background map,
//          section boundary, and the crossings of the shown trajectory up to time t
// The legend button (or key W) switches between the sticky and the non-sticky trajectory.
//
// Data (written from Julia, sticky_traj.jl), relative to
// data/two-boxed-charges/presentation/sticky_traj/:
//   sticky.json, non_sticky.json      { t, x1, x2, sec: { t, y, py } }   (save_sticky_json)
//   background/index.json + 0000.bin                                    (save_background_chunks)
// =====================================================================================

import { clamp, insetsFor, onSlide, registerSlideKey, revealScale, whenReveal } from "./hh-scene.js";

// ---- 1. Settings ---------------------------------------------------------------------
const SETTINGS = {
  trajectories: [
    { file: "sticky.json",     label: "sticky",     color: "#e8c97d" },
    { file: "non_sticky.json", label: "non-sticky", color: "#7ec8c8" },
  ],
  panelGap: 90,                  // CSS px between the two panels
  margin: 0.04,                  // free space around box / section (fraction of its size)
  sectionMomentumLimit: 5,        // show p_R from −5 to +5
  line: { width: 0.9, opacity: 0.45 },     // trajectory in configuration space
  markerSize: 11,                // current position (configuration space)
  sectionPointSize: 2.6,         // crossings of the trajectory
  latestPointSize: 9,            // the newest crossing
  background: { show: true, pointSize: 1.2, color: "rgba(190, 196, 206, 0.35)" },
  boundary: { color: "#e8ebf0", lineWidth: 1.6, samples: 2000 },
  box: { color: "#e8ebf0", lineWidth: 2.5 },
  textColor: "#e8ebf0",
  titleFont: "bold 17px sans-serif",
  tickFont: "15px sans-serif",
  toggleKey: { keyCode: 87, key: "W" },    // S, V, H, J, K, L are taken by reveal.js
};

// Model parameters as in sticky_traj.jl: p = (; C = -1, m1 = 1, m2 = 1, L1 = 1, L2 = 1, del = 1e-8)
const MODEL = { C: -1, m2: 1, L: 1, delta: 1e-8 };
const dataRoot = new URL("../../data/two-boxed-charges/presentation/sticky_traj/", import.meta.url);

// ---- 2. Physics of the section -----------------------------------------------------------
const X1 = -MODEL.delta / 2;                    // section wall, = section_x1(p) in Julia
const WALL = MODEL.L + MODEL.delta / 2;         // outer wall of box 2
const U = x2 => MODEL.C / Math.abs(x2 - X1);
const p2Of = (x2, E) => Math.sqrt(Math.max(0, 2 * MODEL.m2 * (E - U(x2))));
const xMaxOf = E => (E < 0 ? Math.min(WALL, X1 + MODEL.C / E) : WALL);

/** Boundary p_L = 0 as { y: x_R, py: p_R }, sampled along p_R (as in charges-scan-viz.js). */
function sectionBoundary(E, pLimit) {
  const n = SETTINGS.boundary.samples;
  const xOf = p => {
    const denominator = (p * p) / (2 * MODEL.m2) - E;
    return denominator > 0 ? Math.min(WALL, X1 - MODEL.C / denominator) : WALL;
  };
  const ps = [];
  for (let i = 0; i <= n; i += 1) ps.push(pLimit * (2 * i / n - 1));
  const corner = p2Of(WALL, E);
  if (corner > 0 && corner < pLimit) ps.push(corner, -corner);
  ps.sort((a, b) => b - a);
  return ps.map(p => ({ y: xOf(p), py: p }));
}

// ---- 3. Loading (the only place that knows the file formats) -------------------------------
async function fetchOk(name) {
  const response = await fetch(new URL(name, dataRoot));
  if (!response.ok) throw new Error(`Could not load sticky_traj/${name} (${response.status}).`);
  return response;
}

async function loadTrajectory(spec) {
  const data = await (await fetchOk(spec.file)).json();
  const n = data.t.length;
  if (data.x1.length !== n || data.x2.length !== n) {
    throw new Error(`${spec.file}: t, x1 and x2 must have the same length.`);
  }
  return {
    ...spec,
    t: Float64Array.from(data.t),
    x1: Float64Array.from(data.x1),
    x2: Float64Array.from(data.x2),
    sec: {
      t: Float64Array.from(data.sec.t),
      y: Float64Array.from(data.sec.y),
      py: Float64Array.from(data.sec.py),
    },
    tEnd: data.t[n - 1],
  };
}

// background/index.json: { E: [E], box: {ylo, yhi, plo, phi}, files: ["0000.bin"], qmax, … }
// 0000.bin: ntraj::UInt32, (length::UInt32, pair::UInt32) × ntraj, then (y, py)::UInt16 per point.
async function loadBackground() {
  const index = await (await fetchOk("background/index.json")).json();
  const buffer = await (await fetchOk(`background/${index.files[0]}`)).arrayBuffer();
  const view = new DataView(buffer);
  const count = view.getUint32(0, true);
  const { ylo, yhi, plo, phi } = index.box;
  const sy = (yhi - ylo) / index.qmax;
  const sp = (phi - plo) / index.qmax;
  let total = 0;
  for (let k = 0; k < count; k += 1) total += view.getUint32(4 + 8 * k, true);
  const points = new Float32Array(2 * total);
  let offset = 4 + 8 * count;
  for (let i = 0; i < total; i += 1, offset += 4) {
    points[2 * i] = ylo + sy * view.getUint16(offset, true);
    points[2 * i + 1] = plo + sp * view.getUint16(offset + 2, true);
  }
  return { E: index.E[0], box: index.box, points };
}

// ---- 4. Helpers ----------------------------------------------------------------------------
/** Largest index i with times[i] ≤ t (times sorted), or −1. */
function lastAtOrBefore(times, t) {
  let low = 0;
  let high = times.length - 1;
  if (high < 0 || times[0] > t) return -1;
  while (low < high) {
    const middle = (low + high + 1) >> 1;
    if (times[middle] <= t) low = middle; else high = middle - 1;
  }
  return low;
}

/** Linear map of the world rectangle xRange × yRange onto the screen rectangle rect. */
function mapper(rect, xRange, yRange) {
  const sx = rect.width / (xRange[1] - xRange[0]);
  const sy = rect.height / (yRange[1] - yRange[0]);
  return {
    x: v => rect.left + (v - xRange[0]) * sx,
    y: v => rect.top + rect.height - (v - yRange[0]) * sy,
  };
}

/** Nice tick value: the largest 1, 2, 5 × 10ⁿ not above v. */
function niceBelow(v) {
  const magnitude = 10 ** Math.floor(Math.log10(v));
  return [5, 2, 1].map(f => f * magnitude).find(step => step <= v);
}

/** Axis name with subscript, e.g. "x_R". */
function drawName(context, name, x, y) {
  const [base, sub] = name.split("_");
  context.font = "italic 20px serif";
  const wb = context.measureText(base).width;
  context.font = "italic 14px serif";
  const ws = sub ? context.measureText(sub).width + 1 : 0;
  const start = x - (wb + ws) / 2;
  context.textAlign = "left";
  context.textBaseline = "middle";
  context.fillStyle = SETTINGS.textColor;
  context.font = "italic 20px serif";
  context.fillText(base, start, y);
  if (sub) {
    context.font = "italic 14px serif";
    context.fillText(sub, start + wb + 1, y + 6);
  }
}

function prepareCanvas(canvas) {
  const width = canvas.clientWidth;
  const height = canvas.clientHeight;
  if (!width || !height) return null;
  const pixelRatio = Math.min((window.devicePixelRatio || 1) * revealScale(), 3);
  const pixelWidth = Math.round(width * pixelRatio);
  const pixelHeight = Math.round(height * pixelRatio);
  if (canvas.width !== pixelWidth || canvas.height !== pixelHeight) {
    canvas.width = pixelWidth;
    canvas.height = pixelHeight;
  }
  const context = canvas.getContext("2d");
  context.setTransform(pixelRatio, 0, 0, pixelRatio, 0, 0);
  context.clearRect(0, 0, width, height);
  return { context, width, height };
}

// ---- 5. Layout: two panels in the free area --------------------------------------------------
// The configuration panel is a SQUARE (side = min of the available height and half width),
// so one world unit has the same length in x_L and x_R. The section panel takes the rest.
function panels(width, height, inset) {
  const top = inset.top + 34;                       // room for the panel titles
  const bottom = height - inset.bottom - 46;        // room for ticks and axis names
  const left = inset.left + 50;                     // room for the vertical tick labels
  const right = width - inset.right;
  const h = Math.max(bottom - top, 10);
  const side = Math.max(Math.min(h, (right - left - SETTINGS.panelGap) / 2), 10);
  const config = { left, top: top + (h - side) / 2, width: side, height: side };
  const sectionLeft = left + side + SETTINGS.panelGap;
  const section = { left: sectionLeft, top, width: Math.max(right - sectionLeft, 10), height: h };
  return { config, section };
}

// ---- 6. Left panel: configuration space ---------------------------------------------------
function drawConfiguration(context, rect, trajectory, last) {
  const L = MODEL.L;
  const m = SETTINGS.margin * L;
  // Same world length (L + 2m) on both axes and a square rect → equal scaling.
  const map = mapper(rect, [-L - m, m], [-m, L + m]);

  context.fillStyle = SETTINGS.textColor;
  context.font = SETTINGS.titleFont;
  context.textAlign = "center";
  context.textBaseline = "bottom";
  context.fillText("configuration space", rect.left + rect.width / 2, rect.top - 10);

  // The box: x_L ∈ [−L, 0], x_R ∈ [0, L] (δ is far below a pixel).
  context.strokeStyle = SETTINGS.box.color;
  context.lineWidth = SETTINGS.box.lineWidth;
  context.strokeRect(map.x(-L), map.y(L), map.x(0) - map.x(-L), map.y(0) - map.y(L));

  context.font = SETTINGS.tickFont;
  context.textAlign = "center";
  context.textBaseline = "top";
  context.fillText("−L", map.x(-L), map.y(-m) + 4);
  context.fillText("0", map.x(0), map.y(-m) + 4);
  context.textAlign = "right";
  context.textBaseline = "middle";
  context.fillText("0", map.x(-L - m) - 6, map.y(0));
  context.fillText("L", map.x(-L - m) - 6, map.y(L));
  drawName(context, "x_L", map.x(-L / 2), map.y(-m) + 28);
  drawName(context, "x_R", map.x(-L - m) - 30, map.y(L / 2));

  if (last < 0) return;
  const { x1, x2, color } = trajectory;
  context.save();
  context.globalAlpha = SETTINGS.line.opacity;
  context.strokeStyle = color;
  context.lineWidth = SETTINGS.line.width;
  context.lineJoin = "round";
  context.beginPath();
  context.moveTo(map.x(x1[0]), map.y(x2[0]));
  for (let i = 1; i <= last; i += 1) context.lineTo(map.x(x1[i]), map.y(x2[i]));
  context.stroke();
  context.restore();

  context.beginPath();
  context.arc(map.x(x1[last]), map.y(x2[last]), SETTINGS.markerSize / 2, 0, 2 * Math.PI);
  context.fillStyle = color;
  context.fill();
  context.lineWidth = 2;
  context.strokeStyle = "#fff";
  context.stroke();
}

// ---- 7. Right panel: surface of section ----------------------------------------------------
function drawSection(context, rect, background, trajectory, last) {
  const E = background.E;
  const xHigh = xMaxOf(E);
  const dx = SETTINGS.margin * (xHigh - X1);
  const P = SETTINGS.sectionMomentumLimit;
  const map = mapper(rect, [X1 - dx, xHigh + dx], [-P, P]);

  context.fillStyle = SETTINGS.textColor;
  context.font = SETTINGS.titleFont;
  context.textAlign = "center";
  context.textBaseline = "bottom";
  context.fillText(`surface of section, E = ${String(E).replace("-", "−")}`,
    rect.left + rect.width / 2, rect.top - 10);

  // Ticks: x_R = 0 and L (if reachable), p_R = 0 and ± a nice value.
  context.font = SETTINGS.tickFont;
  context.textAlign = "center";
  context.textBaseline = "top";
  context.fillText("0", map.x(0), rect.top + rect.height + 4);
  if (xHigh >= MODEL.L) context.fillText("L", map.x(MODEL.L), rect.top + rect.height + 4);
  const pTick = niceBelow(P);
  context.textAlign = "right";
  context.textBaseline = "middle";
  for (const p of [-pTick, 0, pTick]) {
    context.fillText(String(p).replace("-", "−"), rect.left - 6, map.y(p));
  }
  drawName(context, "x_R", rect.left + rect.width / 2, rect.top + rect.height + 28);
  drawName(context, "p_R", rect.left - 38, rect.top + rect.height / 2 - 30);

  context.save();
  context.beginPath();
  context.rect(rect.left, rect.top, rect.width, rect.height);
  context.clip();

  if (SETTINGS.background.show) {
    const size = SETTINGS.background.pointSize;
    const points = background.points;
    context.fillStyle = SETTINGS.background.color;
    for (let i = 0; i < points.length; i += 2) {
      context.fillRect(map.x(points[i]) - size / 2, map.y(points[i + 1]) - size / 2, size, size);
    }
  }

  context.beginPath();
  sectionBoundary(E, P).forEach((p, i) =>
    (i ? context.lineTo(map.x(p.y), map.y(p.py)) : context.moveTo(map.x(p.y), map.y(p.py))));
  context.strokeStyle = SETTINGS.boundary.color;
  context.lineWidth = SETTINGS.boundary.lineWidth;
  context.stroke();

  const { y, py } = trajectory.sec;
  const size = SETTINGS.sectionPointSize;
  context.fillStyle = trajectory.color;
  for (let k = 0; k <= last; k += 1) {
    context.fillRect(map.x(y[k]) - size / 2, map.y(py[k]) - size / 2, size, size);
  }
  if (last >= 0) {                                  // newest crossing: larger, white rim
    context.beginPath();
    context.arc(map.x(y[last]), map.y(py[last]), SETTINGS.latestPointSize / 2, 0, 2 * Math.PI);
    context.fill();
    context.lineWidth = 1.5;
    context.strokeStyle = "#fff";
    context.stroke();
  }
  context.restore();
}

// ---- 8. The slide ------------------------------------------------------------------------------
async function initializeSticky() {
  const canvas = document.querySelector("#tc-sticky-plot");
  const timeline = document.querySelector("#tc-sticky-timeline");
  const timeLabel = document.querySelector("#tc-sticky-time");
  const status = document.querySelector("#tc-sticky-status");
  if (!canvas || !timeline || !timeLabel || !status) return;
  const container = canvas.closest(".hh-viz");
  const button = container.querySelector(".tc-toggle-sticky");
  const swatch = container.querySelector(".tc-sticky-swatch");
  const name = container.querySelector(".tc-sticky-name");
  const insets = insetsFor(container);

  let data = null;            // { background, trajectories } once loaded
  let current = 0;            // index in SETTINGS.trajectories (0 = sticky)
  let progress = 0;           // 0 … 1 of the current trajectory's time span
  let frame = 0;

  function draw() {
    frame = 0;
    const prepared = prepareCanvas(canvas);
    if (!prepared || !data) return;
    const { context, width, height } = prepared;
    const trajectory = data.trajectories[current];
    const t = progress * trajectory.tEnd;
    const { config, section } = panels(width, height, insets());
    drawConfiguration(context, config, trajectory, lastAtOrBefore(trajectory.t, t));
    const crossings = lastAtOrBefore(trajectory.sec.t, t);
    drawSection(context, section, data.background, trajectory, crossings);
    status.textContent = `${trajectory.label} trajectory: ${crossings + 1} crossings up to this time. ` +
      `Scrub the timeline · ${SETTINGS.toggleKey.key}: switch trajectory.`;
  }
  const render = () => { if (!frame) frame = requestAnimationFrame(draw); };

  function updateLabels() {
    const spec = SETTINGS.trajectories[current];
    const other = SETTINGS.trajectories[1 - current];
    if (swatch) swatch.style.background = spec.color;
    if (name) name.textContent = `${spec.label} trajectory`;
    if (button) {
      button.textContent = `Show ${other.label} (${SETTINGS.toggleKey.key})`;
      button.setAttribute("aria-pressed", String(current === 0));
    }
    const tEnd = data?.trajectories[current].tEnd;
    timeLabel.textContent = tEnd === undefined ? "t = –" : `t = ${Math.round(progress * tEnd)}`;
  }

  function setProgress(value) {
    progress = clamp(value, 0, 1);
    timeline.value = String(Math.round(progress * Number(timeline.max)));
    updateLabels();
    render();
  }

  function setTrajectory(k) {
    current = k;
    updateLabels();
    render();
  }

  timeline.addEventListener("input", () => setProgress(Number(timeline.value) / Number(timeline.max)));
  button?.addEventListener("click", () => {
    setTrajectory(1 - current);
    button.blur();                                   // keep the arrow keys for reveal.js
  });
  registerSlideKey(canvas, { ...SETTINGS.toggleKey, description: "Sticky / non-sticky trajectory" },
    () => setTrajectory(1 - current));
  new ResizeObserver(render).observe(canvas);
  whenReveal().then(reveal => reveal?.on("resize", render));

  // The data (several MB) is fetched only when the slide is shown for the first time.
  let loading = null;
  onSlide(canvas, {
    onEnter: () => {
      loading ??= Promise.all([loadBackground(), Promise.all(SETTINGS.trajectories.map(loadTrajectory))])
        .then(([background, trajectories]) => {
          data = { background, trajectories };
          setTrajectory(current);
        })
        .catch(error => { console.error(error); status.textContent = error.message; });
      setProgress(0);
    },
  });
  updateLabels();
}

initializeSticky().catch(error => {
  console.error(error);
  const status = document.querySelector("#tc-sticky-status");
  if (status) status.textContent = error.message;
});
