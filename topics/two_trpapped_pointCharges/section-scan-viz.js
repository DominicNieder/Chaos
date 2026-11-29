// =====================================================================================
// Slide "Section scan": the Poincaré section Σ = {x = 0, pₓ > 0} for many energies E.
//
// Scroll over the map (or move the slider, or press [ and ]) to step through E.
// Only the current section and SETTINGS.radius sections on either side are kept
// in memory; the rest are fetched when needed.
//
// Shown per energy:
//   • background crossings of 15 trajectories (seeded on the segments AB, AC, CB)
//   • the periodic orbits A, B, C and satellites: ● elliptic, × hyperbolic
//   • the section boundary ½p_y² + V(0, y) = E (open above E_esc = 1/6)
//
// Data (written from Julia, section_scan.jl):
//   <backgroundDir>/index.json + 0000.bin …   save_background_chunks(bg, dir; format = :bin)
//   <orbitsFile> (e.g. scan.json)              save_orbits_json(orbits, path)
// Both paths are set in block 1 (DATA), relative to the data folder of the presentation.
// The loader is block 3; it is the only place that knows the file format.
//
// Controls: scroll = next/previous E (Shift: ×10) · Ctrl + scroll = zoom ·
//           drag = pan · double-click = reset view · [ / ] = previous/next E.
// =====================================================================================

import { drawSectionMapAxes } from "./axis-indicator.js";
import { clamp, insetsFor, onSlide, registerSlideKey, revealScale, whenReveal } from "./hh-scene.js";
import { buildCapGeometry } from "./hh-energy.js";

// ---- 1. Settings ---------------------------------------------------------------------
const SETTINGS = {
  radius: 10,                    // sections kept loaded on each side of the current one
  fitToEnergy: true,             // true: zoom follows the section boundary of the current E
  fitMargin: 0.04,               // free space around the boundary (fraction of its size)
  fitEasing: 0.25,               // 0…1 per frame: how fast the frame follows (1 = jump)
  startEnergy: 0.1342,           // the nearest section is shown first
  shiftSteps: 10,                // Shift + scroll jumps this many sections
  wheelThreshold: 40,            // scroll distance per section step
  backgroundPointSize: 1.6,      // CSS px of the slide
  orbitSize: 8,                  // radius of ● / half-width of × (CSS px); background points are 1.6
  orbitLineWidth: 1.8,           // stroke of ×
  families: { A: "#7ec8c8", B: "#f48484", C: "#e8c97d" },
  familyDefault: "#9ed07a",
  colorByPair: true,             // background coloured by its seed segment (legend button)
  pairColors: { AB: "rgba(174,135,247,0.6)", AC: "rgba(126,168,232,0.6)", CB: "rgba(240,165,107,0.6)" },
  singleColor: "rgba(200,205,215,0.5)",
  // Long trajectories started next to an unstable orbit (pair "U" + orbit name, e.g. "UB"):
  // drawn in the colour of that orbit, always (also with "Colour by segment" off).
  unstableAlpha: 0.7,
  boundary: { color: "#e8ebf0", lineWidth: 1.6, samples: 256 },
  labelFont: "bold 16px sans-serif",
  // Soft coordinate grid with regular spacing in (y, p_y). The spacing is chosen from
  // 1, 2, 5 × 10ⁿ so major lines are at least majorPx apart; minor lines (major / 5)
  // fade in as you zoom, so zooming is visible as the grid opening up.
  grid: {
    show: true,
    majorPx: 110,              // minimum distance of labelled lines (CSS px)
    rgb: "232, 235, 240",
    axisAlpha: 0.32,           // y = 0 and p_y = 0
    majorAlpha: 0.13,
    minorAlpha: 0.06,
    labelAlpha: 0.6,
    labelFont: "14px sans-serif",
  },
  labelColor: "#e8ebf0",
};
const ESCAPE_ENERGY = 1 / 6;
// ---- Where the data is: paths relative to data/henon-heiles/presentation/ -------------
const DATA = {
  backgroundDir: "poincare-scan/scan1/background/",   // index.json + 0000.bin, 0001.bin, …
  orbitsFile: "poincare-scan/scan1/scan.json",         // periodic orbits (null: none)
};
const dataBase = new URL("../../data/henon-heiles/presentation/", import.meta.url);
const backgroundRoot = new URL(DATA.backgroundDir.replace(/\/?$/, "/"), dataBase);

// ---- 2. Small helpers --------------------------------------------------------------------
async function fetchJson(url, name) {
  const response = await fetch(url);
  if (!response.ok) throw new Error(`Could not load ${name} (${response.status}).`);
  return response.json();
}

/** Index of the entry of the sorted array `values` closest to x. */
function nearest(values, x) {
  let low = 0;
  let high = values.length - 1;
  if (high < 0) return -1;
  while (high - low > 1) {
    const middle = (low + high) >> 1;
    if (values[middle] < x) low = middle; else high = middle;
  }
  return Math.abs(values[low] - x) <= Math.abs(values[high] - x) ? low : high;
}

const V0 = y => 0.5 * y * y - (y * y * y) / 3;          // V(0, y)

/**
 * The section boundary at x = 0 as polylines of { y, py } points.
 * Below E_esc: the closed curve (outline of the cut face, as on the Poincaré-map slide).
 * Above E_esc: open towards large y, drawn up to yMax.
 */
function sectionBoundary(energy, yMax) {
  if (energy < ESCAPE_ENERGY) {
    const cap = buildCapGeometry(0, energy, SETTINGS.boundary.samples);
    if (!cap.interval) return [];
    const points = [];
    for (let i = 0; i < cap.outline.length; i += 3) {
      points.push({ y: cap.outline[i + 1], py: cap.outline[i + 2] });   // outline is (x, y, p_y)
    }
    return [{ points, closed: true }];
  }
  let low = -10;                                          // V(0, y) = E has one root y < 0
  let high = 0;
  for (let i = 0; i < 80; i += 1) {
    const middle = (low + high) / 2;
    if (V0(middle) > energy) low = middle; else high = middle;
  }
  const n = SETTINGS.boundary.samples;
  const upper = [];
  for (let i = 0; i <= n; i += 1) {
    const y = high + ((yMax - high) * i) / n;
    upper.push({ y, py: Math.sqrt(Math.max(0, 2 * (energy - V0(y)))) });
  }
  const lower = upper.map(p => ({ y: p.y, py: -p.py })).reverse();
  return [{ points: [...lower, ...upper], closed: false }];
}

/** Colour of the long trajectory near unstable orbit `name` (e.g. "B" or "A.1/4.1"). */
function unstableColor(name) {
  const hex = SETTINGS.families[name.split(".")[0]] ?? SETTINGS.familyDefault;
  const n = parseInt(hex.slice(1), 16);
  return `rgba(${(n >> 16) & 255}, ${(n >> 8) & 255}, ${n & 255}, ${SETTINGS.unstableAlpha})`;
}

/** Nice grid spacing: the smallest 1, 2, 5 × 10ⁿ that is at least `minimum`. */
function niceStep(minimum) {
  const magnitude = 10 ** Math.floor(Math.log10(minimum));
  return [1, 2, 5, 10].map(f => f * magnitude).find(step => step >= minimum * (1 - 1e-9));
}

function formatTick(value, step) {
  const digits = Math.max(0, -Math.floor(Math.log10(step) + 1e-9));
  const text = (Math.abs(value) < step * 1e-6 ? 0 : value).toFixed(digits);
  return text.replace("-", "−");
}

/** Regular (y, p_y) grid over `rect` (CSS px); minor lines fade in with the zoom. */
function drawGrid(context, rect, { sx, sy, scale, toY, toPy }) {
  const g = SETTINGS.grid;
  const major = niceStep(g.majorPx / scale);
  const minor = major / 5;
  const minorFade = clamp((minor * scale - 6) / 24, 0, 1);    // 0 when minor lines are < 6 px apart
  const yRange = [toY(rect.left), toY(rect.right)];
  const pRange = [toPy(rect.bottom), toPy(rect.top)];
  const isMultiple = (v, step) => Math.abs(v / step - Math.round(v / step)) < 1e-6;

  context.save();
  context.beginPath();
  context.rect(rect.left, rect.top, rect.right - rect.left, rect.bottom - rect.top);
  context.clip();
  context.lineWidth = 1;
  const line = (alpha, draw) => {
    if (alpha <= 0) return;
    context.strokeStyle = `rgba(${g.rgb}, ${alpha})`;
    context.beginPath();
    draw();
    context.stroke();
  };
  const alphaFor = value => (Math.abs(value) < minor * 1e-6 ? g.axisAlpha
    : isMultiple(value, major) ? g.majorAlpha : g.minorAlpha * minorFade);

  for (let i = Math.ceil(yRange[0] / minor); i * minor <= yRange[1]; i += 1) {
    const y = i * minor;
    const X = Math.round(sx(y)) + 0.5;
    line(alphaFor(y), () => { context.moveTo(X, rect.top); context.lineTo(X, rect.bottom); });
  }
  for (let i = Math.ceil(pRange[0] / minor); i * minor <= pRange[1]; i += 1) {
    const py = i * minor;
    const Y = Math.round(sy(py)) + 0.5;
    line(alphaFor(py), () => { context.moveTo(rect.left, Y); context.lineTo(rect.right, Y); });
  }

  // Labels of the major lines: along the bottom (y) and the left edge (p_y).
  context.fillStyle = `rgba(${g.rgb}, ${g.labelAlpha})`;
  context.font = g.labelFont;
  context.textAlign = "center";
  context.textBaseline = "bottom";
  for (let i = Math.ceil(yRange[0] / major); i * major <= yRange[1]; i += 1) {
    const X = sx(i * major);
    if (X < rect.left + 70) continue;                   // keep the corner free for the axis arrows
    context.fillText(formatTick(i * major, major), X, rect.bottom - 4);
  }
  context.textAlign = "left";
  context.textBaseline = "middle";
  for (let i = Math.ceil(pRange[0] / major); i * major <= pRange[1]; i += 1) {
    const Y = sy(i * major);
    if (Y > rect.bottom - 70) continue;
    context.fillText(formatTick(i * major, major), rect.left + 6, Y);
  }
  context.restore();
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

// ---- 3. Loading (the only place that knows the file format) --------------------------------
// background/index.json: { E: [...], files: [...], pairs: [...], box: {ylo, yhi, plo, phi}, qmax }
// background/kkkk.bin, little-endian:
//   ntraj::UInt32, (length::UInt32, pairIndex::UInt32) × ntraj, then (y, p_y)::UInt16 per point,
//   quantised to the box: y = ylo + (yhi − ylo) · q / qmax.
// scan.json: { families: { A: { E, y, py, T, trM }, …, "A.1/4.1": {…} } }

class SectionCache {
  constructor(index) {
    this.index = index;
    this.base = backgroundRoot;
    this.promises = new Map();                            // k → Promise<trajectories>
    this.ready = new Map();                               // k → trajectories
  }

  async load(k) {
    const name = this.index.files[k];
    const response = await fetch(new URL(name, this.base));
    if (!response.ok) throw new Error(`Could not load ${DATA.backgroundDir}${name} (${response.status}).`);
    return this.decode(await response.arrayBuffer());
  }

  decode(buffer) {
    const view = new DataView(buffer);
    const count = view.getUint32(0, true);
    const { ylo, yhi, plo, phi } = this.index.box;
    const sy = (yhi - ylo) / this.index.qmax;
    const sp = (phi - plo) / this.index.qmax;
    let offset = 4 + 8 * count;
    const trajectories = [];
    for (let t = 0; t < count; t += 1) {
      const length = view.getUint32(4 + 8 * t, true);
      const pair = this.index.pairs[view.getUint32(8 + 8 * t, true)];
      const points = new Float32Array(2 * length);
      for (let i = 0; i < length; i += 1, offset += 4) {
        points[2 * i] = ylo + sy * view.getUint16(offset, true);
        points[2 * i + 1] = plo + sp * view.getUint16(offset + 2, true);
      }
      trajectories.push({ pair, points });
    }
    // Sanity check: quantised data that is all identical points to a problem in the export.
    const all = trajectories.flatMap(t => [...t.points]);
    trajectories.pointCount = all.length / 2;
    if (all.length > 4 && all.every((v, i) => v === all[i % 2])) {
      console.warn("section-scan-viz: all background points are identical – check the box in index.json", this.index.box);
    }
    return trajectories;
  }

  get(k) {
    if (!this.promises.has(k)) {
      const promise = this.load(k).then(trajectories => {
        if (this.promises.get(k) === promise) this.ready.set(k, trajectories);
        return trajectories;
      });
      promise.catch(() => this.promises.delete(k));
      this.promises.set(k, promise);
    }
    return this.promises.get(k);
  }

  peek(k) { return this.ready.get(k) ?? null; }

  /** Load k first, then its neighbours outwards; forget everything further away. */
  focus(k) {
    const current = this.get(k);
    const total = this.index.E.length;
    for (let d = 1; d <= SETTINGS.radius; d += 1) {
      for (const j of [k + d, k - d]) if (j >= 0 && j < total) this.get(j);
    }
    for (const j of [...this.promises.keys()]) {
      if (Math.abs(j - k) > SETTINGS.radius) { this.promises.delete(j); this.ready.delete(j); }
    }
    return current;
  }
}

function readFamilies(scan) {
  return Object.entries(scan?.families ?? {}).map(([name, f]) => {
    const order = f.E.map((_, i) => i).sort((a, b) => f.E[a] - f.E[b]);
    const pick = values => (values ? order.map(i => values[i]) : null);
    return {
      name,
      satellite: name.includes("."),
      color: SETTINGS.families[name.split(".")[0]] ?? SETTINGS.familyDefault,
      E: pick(f.E), y: pick(f.y), py: pick(f.py), T: pick(f.T), trM: pick(f.trM),
    };
  });
}

// ---- 4. The slide ------------------------------------------------------------------------------
async function initializeSectionScan() {
  // 4a. Elements of this slide (ids/classes from slides.qmd).
  const canvas = document.querySelector("#hh-section-scan-plot");
  const slider = document.querySelector("#hh-section-scan-energy");
  const energyLabel = document.querySelector("#hh-section-scan-value");
  const status = document.querySelector("#hh-section-scan-status");
  if (!canvas || !slider || !energyLabel || !status) return;
  const container = canvas.closest(".hh-viz");
  const legend = container.querySelector(".hh-scan-legend");
  const insets = insetsFor(container);


  // 4b. Data: index and orbits now (small); background sections when the slide is shown.
  const [index, scan] = await Promise.all([
    fetchJson(new URL("index.json", backgroundRoot), `${DATA.backgroundDir}index.json`),
    DATA.orbitsFile
      ? fetchJson(new URL(DATA.orbitsFile, dataBase), DATA.orbitsFile)
          .catch(error => { console.warn(error); return null; })
      : null,
  ]);
  const energies = index.E;
  const total = energies.length;
  const cache = new SectionCache(index);
  const families = readFamilies(scan)
    .sort((a, b) => a.satellite - b.satellite || a.name.localeCompare(b.name));
  // An orbit is shown if it lies within half a section step of the current energy.
  const tolerance = total > 1 ? 0.5 * (energies[total - 1] - energies[0]) / (total - 1) : Infinity;

  // View bounds. fitToEnergy: follow the section boundary of the current E (the region
  // grows with E); otherwise one fixed frame for all energies.
  const { ylo, yhi, plo, phi } = index.box;
  const extent = points => ({
    y: [Math.min(...points.map(p => p.y)), Math.max(...points.map(p => p.y))],
    py: [Math.min(...points.map(p => p.py)), Math.max(...points.map(p => p.py))],
  });
  const withMargin = b => {
    const m = SETTINGS.fitMargin;
    const dy = m * (b.y[1] - b.y[0]);
    const dp = m * (b.py[1] - b.py[0]);
    return { y: [b.y[0] - dy, b.y[1] + dy], py: [b.py[0] - dp, b.py[1] + dp] };
  };
  const largest = sectionBoundary(Math.min(energies[total - 1], ESCAPE_ENERGY - 1e-9), yhi)[0]?.points ?? [];
  const fixedBounds = withMargin(extent([...largest, { y: ylo, py: plo }, { y: yhi, py: phi }]));

  function targetBounds(E) {
    if (!SETTINGS.fitToEnergy) return fixedBounds;
    // Above E_esc the region is open: show it up to the furthest background point.
    const points = sectionBoundary(E, yhi).flatMap(part => part.points);
    return points.length ? withMargin(extent(points)) : fixedBounds;
  }
  let bounds = null;                                       // shown bounds, eased towards the target

  // 4c. Legend.
  let colorByPair = SETTINGS.colorByPair;
  if (legend) {
    const swatch = color => `<i class="hh-legend-swatch" style="background: ${color}"></i>`;
    legend.innerHTML =
      families.filter(f => !f.satellite).map(f => `<span>${swatch(f.color)}${f.name}</span>`).join("") +
      `<span>${swatch("currentColor")}elliptic</span>` +
      `<span><b style="font-size: 1.1em; line-height: 1">×</b>hyperbolic</span>` +
      `<span><i class="hh-legend-line" style="background: ${SETTINGS.boundary.color}"></i>Section boundary</span>` +
      (index.pairs.some(pair => pair.startsWith("U")) ? "<span>· · · near unstable orbit</span>" : "") +
      `<button type="button" class="hh-toggle-pairs" aria-pressed="${colorByPair}">Colour by segment</button>`;
    const button = legend.querySelector(".hh-toggle-pairs");
    button.addEventListener("click", () => {
      colorByPair = !colorByPair;
      button.setAttribute("aria-pressed", String(colorByPair));
      button.blur();                                       // keep the arrow keys for reveal.js
      render();
    });
  }

  // 4d. Drawing.
  const view = { zoom: 1, panX: 0, panY: 0 };
  let k = nearest(energies, SETTINGS.startEnergy);
  let loading = false;
  let frame = 0;

  function draw() {
    frame = 0;
    const prepared = prepareCanvas(canvas);
    if (!prepared) return;
    const { context, width, height } = prepared;
    const E = energies[k];
    // Ease the frame towards the bounds of this energy (smooth while scrolling).
    const target = targetBounds(E);
    if (!bounds) bounds = target;
    let settled = true;
    for (const axis of ["y", "py"]) {
      for (const i of [0, 1]) {
        const gap = target[axis][i] - bounds[axis][i];
        if (Math.abs(gap) > 1e-4 * (target[axis][1] - target[axis][0])) {
          bounds[axis][i] += SETTINGS.fitEasing * gap;
          settled = false;
        } else {
          bounds[axis][i] = target[axis][i];
        }
      }
    }
    if (!settled) frame = requestAnimationFrame(draw);
    const spanY = Math.max(bounds.y[1] - bounds.y[0], 1e-9);
    const spanPy = Math.max(bounds.py[1] - bounds.py[0], 1e-9);
    const inset = insets();
    const areaWidth = width - inset.left - inset.right - 48;
    const areaHeight = height - inset.top - inset.bottom - 24;
    const scale = Math.min(areaWidth / spanY, areaHeight / spanPy) * view.zoom;
    const centerY = (bounds.y[0] + bounds.y[1]) / 2;
    const centerPy = (bounds.py[0] + bounds.py[1]) / 2;
    const middleX = inset.left + (width - inset.left - inset.right) / 2;
    const middleY = inset.top + (height - inset.top - inset.bottom) / 2;
    const sx = y => middleX + view.panX + (y - centerY) * scale;
    const sy = py => middleY + view.panY - (py - centerPy) * scale;

    // Soft coordinate grid in the figure area.
    if (SETTINGS.grid.show) {
      drawGrid(context, {
        left: inset.left, right: width - inset.right, top: inset.top, bottom: height - inset.bottom,
      }, { sx, sy, scale, toY: X => centerY + (X - middleX - view.panX) / scale,
           toPy: Y => centerPy - (Y - middleY - view.panY) / scale });
    }

    // Background crossings.
    const trajectories = cache.peek(k);
    if (trajectories) {
      const size = SETTINGS.backgroundPointSize;
      for (const { pair, points } of trajectories) {
        context.fillStyle = pair.startsWith("U") ? unstableColor(pair.slice(1))
          : colorByPair ? SETTINGS.pairColors[pair] ?? SETTINGS.singleColor : SETTINGS.singleColor;
        for (let i = 0; i < points.length; i += 2) {
          context.fillRect(sx(points[i]) - size / 2, sy(points[i + 1]) - size / 2, size, size);
        }
      }
    }

    // Section boundary.
    const yEdge = centerY + (width - middleX - view.panX) / scale;       // right edge of the canvas
    for (const { points, closed } of sectionBoundary(E, Math.max(yEdge, bounds.y[1]))) {
      context.beginPath();
      points.forEach((p, i) => (i ? context.lineTo(sx(p.y), sy(p.py)) : context.moveTo(sx(p.y), sy(p.py))));
      if (closed) context.closePath();
      context.strokeStyle = SETTINGS.boundary.color;
      context.lineWidth = SETTINGS.boundary.lineWidth;
      context.stroke();
    }

    // Periodic orbits at this energy.
    const shown = [];
    context.font = SETTINGS.labelFont;
    context.textAlign = "left";
    context.textBaseline = "bottom";
    for (const f of families) {
      const j = nearest(f.E, E);
      if (j < 0 || Math.abs(f.E[j] - E) > tolerance) continue;
      const x = sx(f.y[j]);
      const y = sy(f.py[j]);
      const trace = f.trM?.[j];
      const known = Number.isFinite(trace);               // no tr M in scan.json → stability unknown
      const elliptic = known && Math.abs(trace - 2) < 2;
      const r = SETTINGS.orbitSize;
      context.fillStyle = context.strokeStyle = f.color;
      context.lineWidth = SETTINGS.orbitLineWidth;
      context.lineCap = "round";
      context.beginPath();
      if (known && !elliptic) {                           // hyperbolic: ×
        context.moveTo(x - r, y - r); context.lineTo(x + r, y + r);
        context.moveTo(x - r, y + r); context.lineTo(x + r, y - r);
        context.lineWidth = SETTINGS.orbitLineWidth;
        context.stroke();
      } else {                                            // elliptic: ●
        context.arc(x, y, r, 0, 2 * Math.PI);
        if (!known) context.globalAlpha = 0.45;            // faded: no tr M in the data
        context.fill();
        context.globalAlpha = 1;
      }
      context.fillStyle = SETTINGS.labelColor;
      context.fillText(f.name, x + r + 4, y - 4);
      shown.push({ f, j, trace, elliptic });
    }

    context.save();
    context.translate(Math.max(0, inset.left - 24), 0);   // axis arrows at the figure's corner
    drawSectionMapAxes(context, height - inset.bottom + 50);   // arrows just above the controls bar
    context.restore();

    // Text under the slider.
    const orbitText = shown.filter(s => !s.f.satellite).map(({ f, j, trace, elliptic }) =>
      `${f.name}: T = ${f.T[j].toFixed(3)}${!Number.isFinite(trace) ? ", stability unknown (no tr M)" : elliptic ? ", elliptic" : ", hyperbolic"}`).join(" · ");
    status.textContent = loading
      ? "Loading section…"
      : `${orbitText}${orbitText ? " — " : ""}` +
        (trajectories ? `${trajectories.length} background orbits, ${trajectories.pointCount} points. ` : "No background for this E. ") +
        "Scroll: change E (Shift ×10) · Ctrl + scroll: zoom · drag: pan.";
  }
  const render = () => { if (!frame) frame = requestAnimationFrame(draw); };

  function setSection(next) {
    k = clamp(Math.round(next), 0, total - 1);
    slider.value = String(k);
    const E = energies[k];
    energyLabel.textContent = `E = ${E.toFixed(5)}${E >= ESCAPE_ENERGY ? " > E_esc" : ""}`;
    const promise = cache.focus(k);
    loading = !cache.peek(k);
    render();
    if (loading) {
      const wanted = k;
      promise.then(() => { if (k === wanted) { loading = false; render(); } })
        .catch(error => {
          console.error(error);
          if (k === wanted) { loading = false; status.textContent = error.message; }
        });
    }
  }

  // 4e. Controls.
  slider.min = "0";
  slider.max = String(total - 1);
  slider.step = "1";
  slider.addEventListener("input", () => setSection(Number(slider.value)));

  let wheel = 0;
  canvas.addEventListener("wheel", event => {
    event.preventDefault();
    if (event.ctrlKey) {                                   // zoom around the pointer
      const rect = canvas.getBoundingClientRect();
      const s = revealScale();
      const pointerX = (event.clientX - rect.left) / s - canvas.clientWidth / 2;
      const pointerY = (event.clientY - rect.top) / s - canvas.clientHeight / 2;
      const previous = view.zoom;
      view.zoom = clamp(view.zoom * Math.exp(-event.deltaY * 0.002), 0.5, 80);
      const ratio = view.zoom / previous;
      view.panX = pointerX - (pointerX - view.panX) * ratio;
      view.panY = pointerY - (pointerY - view.panY) * ratio;
      render();
      return;
    }
    wheel += event.deltaY || event.deltaX;                // Shift + scroll is horizontal on some systems
    if (Math.abs(wheel) >= SETTINGS.wheelThreshold) {
      setSection(k + Math.sign(wheel) * (event.shiftKey ? SETTINGS.shiftSteps : 1));
      wheel = 0;
    }
  }, { passive: false });

  let dragPosition;
  canvas.addEventListener("pointerdown", event => {
    if (event.button !== 0) return;
    dragPosition = { x: event.clientX, y: event.clientY };
    canvas.setPointerCapture(event.pointerId);
    canvas.style.cursor = "grabbing";
  });
  canvas.addEventListener("pointermove", event => {
    if (!dragPosition) return;
    const s = revealScale();
    view.panX += (event.clientX - dragPosition.x) / s;
    view.panY += (event.clientY - dragPosition.y) / s;
    dragPosition = { x: event.clientX, y: event.clientY };
    render();
  });
  const endDrag = () => { dragPosition = undefined; canvas.style.cursor = "grab"; };
  canvas.addEventListener("pointerup", endDrag);
  canvas.addEventListener("pointercancel", endDrag);
  canvas.addEventListener("lostpointercapture", endDrag);
  canvas.addEventListener("dblclick", () => { Object.assign(view, { zoom: 1, panX: 0, panY: 0 }); render(); });
  canvas.style.cursor = "grab";

  registerSlideKey(canvas, { keyCode: 221, key: "]", description: "Next energy (section scan)" },
    () => setSection(k + 1));
  registerSlideKey(canvas, { keyCode: 219, key: "[", description: "Previous energy (section scan)" },
    () => setSection(k - 1));

  new ResizeObserver(render).observe(canvas);
  whenReveal().then(reveal => reveal?.on("resize", render));

  // 4f. Background sections are fetched only once the slide is shown.
  let started = false;
  onSlide(canvas, {
    onEnter: () => {
      if (!started) { started = true; setSection(k); } else render();
    },
  });
  energyLabel.textContent = `E = ${energies[k].toFixed(5)}`;
  slider.value = String(k);
  render();
}

initializeSectionScan().catch(error => {
  console.error(error);
  const status = document.querySelector("#hh-section-scan-status");
  if (status) status.textContent = error.message;
});