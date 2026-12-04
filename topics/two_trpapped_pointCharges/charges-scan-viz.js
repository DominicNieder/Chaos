// =====================================================================================
// Slides "Section scan I–III" of the two confined point charges.
//
// Every  <div class="hh-viz tc-scan" data-scan-dir="…">  on the page becomes one scan:
// the surface of section (x_R, p_R) at the wall x_L = ∂ℬ(1R) for many energies E.
//   • crossings of all seed trajectories: one colour, small points
//   • the section boundary p_L = 0:  p_R²/(2m) + C/|x_R − x_L| = E
//
// Data (written from Julia, collect_and_save_scan → save_background_chunks(…; format = :bin)):
//   data/two-boxed-charges/presentation/<data-scan-dir>/background/index.json + 0000.bin …
//
// Controls: scroll = next/previous E (Shift: ×10) · Ctrl + scroll = zoom ·
//           drag = pan · double-click = reset view · [ / ] = previous/next E.
// =====================================================================================
 
import { drawSectionMapAxes } from "./axis-indicator.js";
import { clamp, insetsFor, onSlide, registerSlideKey, revealScale, whenReveal } from "./hh-scene.js";
 
// ---- 1. Settings ---------------------------------------------------------------------
const SETTINGS = {
  pointSize: 1.2,                                  // CSS px of the slide
  pointColor: "rgba(190, 196, 206, 0.6)",          // all crossings in one colour
  boundary: { color: "#e8ebf0", lineWidth: 1.6, samples: 4000 },   // points along p_R
  fitMargin: 0.04,                                 // free space around the section (fraction)
  // p_R diverges at a collision (x_R → x_L). The frame uses these quantiles of the
  // crossings' p_R instead of the extremes, so single spikes do not shrink the picture.
  pQuantiles: [0.005, 0.995],
  fitEasing: 0.25,                                 // 0…1 per frame (1 = jump)
  shiftSteps: 10,
  wheelThreshold: 40,
  radius: 3,                                       // sections kept loaded on each side
  maxPerOrbit: 2000,                               // only the first crossings of each orbit
                                                   // are used (null: all)
  axisLabels: { x: "x_R", y: "p_R" },
  labelColor: "#e8ebf0",
  grid: {
    show: true,
    majorPx: 110,
    rgb: "232, 235, 240",
    axisAlpha: 0.32,
    majorAlpha: 0.13,
    minorAlpha: 0.06,
    labelAlpha: 0.6,
    labelFont: "14px sans-serif",
  },
};
 
// Model parameters (as in the Julia run: p = (; C = -1, m1 = 1, m2 = 1, L1 = 1, L2 = 1, del)).
// The boundary below is written for the attractive case C < 0.
const MODEL = { C: -1, m2: 1, L: 1, delta: 1e-15 };
 
const dataBase = new URL("../../data/two-boxed-charges/presentation/", import.meta.url);
 
// ---- 2. Physics of the section ---------------------------------------------------------
const X1 = MODEL.delta / 2;                       // section wall ∂ℬ(1R) = +δ/2
const WALL = MODEL.L + MODEL.delta / 2;           // outer wall ∂ℬ(2R) = L + δ/2
const U = x2 => MODEL.C / Math.abs(x2 - X1);      // interaction energy on the section
const p2Of = (x2, E) => Math.sqrt(Math.max(0, 2 * MODEL.m2 * (E - U(x2))));
 
/**
 * Same as uc(c) in section_maps.jl: the root u of 2/π (atan u + u/(1+u²)) = c.
 * The frame p_R ∈ ±u_c · √(2m|E|) (with x_R ∈ [x_L, x_L + |C|/|E|]) then holds the same
 * fraction c of the section at every E < 0, i.e. the shown volume is conserved.
 */
function uc(c) {
  const g = u => (2 / Math.PI) * (Math.atan(u) + u / (1 + u * u)) - c;
  let low = 0;
  let high = 1e6;
  for (let i = 0; i < 200; i += 1) {
    const middle = (low + high) / 2;
    if (g(middle) < 0) low = middle; else high = middle;
  }
  return (low + high) / 2;
}
 
/** Largest reachable x_R: the turning point x_L + |C|/|E| (E < 0), else the outer wall. */
function xMaxOf(E) {
  return E < 0 ? Math.min(WALL, X1 + MODEL.C / E) : WALL;
}
 
/**
 * Boundary p_L = 0 as a polyline of { y: x_R, py: p_R }, sampled along p_R:
 *   x_R − x_L = |C| / (p_R²/2m − E),  capped at the outer wall x_R = L.
 * This is smooth everywhere (also at the tip x_R,max), and the collision side
 * (|p_R| → ∞) simply ends at ±pLimit. The corners at the wall are added exactly.
 */
function sectionBoundary(E, pLimit) {
  const n = SETTINGS.boundary.samples;
  const xOf = p => {
    const denominator = (p * p) / (2 * MODEL.m2) - E;
    return denominator > 0 ? Math.min(WALL, X1 + -MODEL.C / denominator) : WALL;
  };
  const ps = [];
  for (let i = 0; i <= n; i += 1) ps.push(pLimit * (2 * i / n - 1));
  const corner = p2Of(WALL, E);                       // |p_R| where the curve meets the wall
  if (corner > 0 && corner < pLimit) ps.push(corner, -corner);
  ps.sort((a, b) => b - a);                           // from +pLimit down to −pLimit
  return ps.map(p => ({ y: xOf(p), py: p }));
}
 
// ---- 3. Helpers (grid, canvas) ------------------------------------------------------------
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
 
function niceStep(minimum) {
  const magnitude = 10 ** Math.floor(Math.log10(minimum));
  return [1, 2, 5, 10].map(f => f * magnitude).find(step => step >= minimum * (1 - 1e-9));
}
 
function formatTick(value, step) {
  const digits = Math.max(0, -Math.floor(Math.log10(step) + 1e-9));
  return (Math.abs(value) < step * 1e-6 ? 0 : value).toFixed(digits).replace("-", "−");
}
 
function formatEnergy(E) {
  return Number(E.toPrecision(5)).toString().replace("-", "−");
}
 
function drawGrid(context, rect, { sx, sy, scale, toY, toPy }) {
  const g = SETTINGS.grid;
  const major = niceStep(g.majorPx / scale);
  const minor = major / 5;
  const minorFade = clamp((minor * scale - 6) / 24, 0, 1);
  const yRange = [toY(rect.left), toY(rect.right)];
  const pRange = [toPy(rect.bottom), toPy(rect.top)];
  const isMultiple = (v, step) => Math.abs(v / step - Math.round(v / step)) < 1e-6;
  const alphaFor = v => (Math.abs(v) < minor * 1e-6 ? g.axisAlpha
    : isMultiple(v, major) ? g.majorAlpha : g.minorAlpha * minorFade);
 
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
  for (let i = Math.ceil(yRange[0] / minor); i * minor <= yRange[1]; i += 1) {
    const X = Math.round(sx(i * minor)) + 0.5;
    line(alphaFor(i * minor), () => { context.moveTo(X, rect.top); context.lineTo(X, rect.bottom); });
  }
  for (let i = Math.ceil(pRange[0] / minor); i * minor <= pRange[1]; i += 1) {
    const Y = Math.round(sy(i * minor)) + 0.5;
    line(alphaFor(i * minor), () => { context.moveTo(rect.left, Y); context.lineTo(rect.right, Y); });
  }
  context.fillStyle = `rgba(${g.rgb}, ${g.labelAlpha})`;
  context.font = g.labelFont;
  context.textAlign = "center";
  context.textBaseline = "bottom";
  for (let i = Math.ceil(yRange[0] / major); i * major <= yRange[1]; i += 1) {
    const X = sx(i * major);
    if (X < rect.left + 70) continue;                   // corner free for the axis arrows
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
 
// ---- 4. Loading (the only place that knows the file format) --------------------------------
// background/index.json: { E: [...], files: [...], pairs: [...], qmax,
//                           boxes: [{ylo, yhi, plo, phi}, …] }   one box per energy
//                           (save_scan_adaptive.jl); older exports: one  box  for all.
// background/kkkk.bin, little-endian:
//   ntraj::UInt32, (length::UInt32, pairIndex::UInt32) × ntraj, then per point either
//   (x_R, p_R)::Float32           if index.json has  encoding: "float32"  (exact), or
//   (x_R, p_R)::UInt16            otherwise, quantised to the box of energy k:
//                                 x_R = ylo + (yhi − ylo) · q / qmax.
class SectionCache {
  constructor(index, base) {
    this.index = index;
    this.base = base;
    this.promises = new Map();
    this.ready = new Map();
  }
 
  async load(k) {
    const name = this.index.files[k];
    const response = await fetch(new URL(name, this.base));
    if (!response.ok) throw new Error(`Could not load background/${name} (${response.status}).`);
    return this.decode(await response.arrayBuffer(), k);
  }
 
  decode(buffer, k) {
    const view = new DataView(buffer);
    const count = view.getUint32(0, true);
    const box = this.index.boxes?.[k] ?? this.index.box;
    if (!box) throw new Error("index.json has neither boxes nor box.");
    const { ylo, yhi, plo, phi } = box;
    // "float32": exact points (8 bytes); otherwise UInt16 quantised to the box (4 bytes).
    const exact = this.index.encoding === "float32";
    const bytes = exact ? 8 : 4;
    const sy = exact ? 0 : (yhi - ylo) / this.index.qmax;
    const sp = exact ? 0 : (phi - plo) / this.index.qmax;
    let offset = 4 + 8 * count;
    const lengths = Array.from({ length: count }, (_, t) => view.getUint32(4 + 8 * t, true));
    const stored = lengths.reduce((a, b) => a + b, 0);
    // Only the first maxPerOrbit crossings of each orbit (drawing millions is slow).
    const keep = n => (SETTINGS.maxPerOrbit ? Math.min(n, SETTINGS.maxPerOrbit) : n);
    const total = lengths.reduce((a, n) => a + keep(n), 0);
    const points = new Float32Array(2 * total);         // all crossings, one colour
    let i = 0;
    for (const n of lengths) {
      for (let j = 0; j < keep(n); j += 1, i += 1) {
        const at = offset + bytes * j;
        if (exact) {
          points[2 * i] = view.getFloat32(at, true);
          points[2 * i + 1] = view.getFloat32(at + 4, true);
        } else {
          points[2 * i] = ylo + sy * view.getUint16(at, true);
          points[2 * i + 1] = plo + sp * view.getUint16(at + 2, true);
        }
      }
      offset += bytes * n;                                // next orbit
    }
    // Robust p_R range for the frame (see SETTINGS.pQuantiles).
    const ps = Float32Array.from({ length: total }, (_, i) => Math.abs(points[2 * i + 1])).sort();
    const pFrame = total ? ps[Math.min(total - 1, Math.floor(SETTINGS.pQuantiles[1] * total))] : 0;
    return { trajectories: count, points, pointCount: total, stored, pFrame, xStep: sy, pStep: sp };
  }
 
  get(k) {
    if (!this.promises.has(k)) {
      const promise = this.load(k).then(section => {
        if (this.promises.get(k) === promise) this.ready.set(k, section);
        return section;
      });
      promise.catch(() => this.promises.delete(k));
      this.promises.set(k, promise);
    }
    return this.promises.get(k);
  }
 
  peek(k) { return this.ready.get(k) ?? null; }
 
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
 
// ---- 5. One scan slide ------------------------------------------------------------------------
async function initializeScan(container) {
  const canvas = container.querySelector(".tc-scan-plot");
  const slider = container.querySelector(".tc-scan-energy");
  const energyLabel = container.querySelector(".tc-scan-value");
  const status = container.querySelector(".tc-scan-status");
  if (!canvas || !slider || !energyLabel || !status) return;
  const insets = insetsFor(container);
  const backgroundRoot = new URL(`${container.dataset.scanDir.replace(/\/?$/, "/")}background/`, dataBase);
 
  try {
    const response = await fetch(new URL("index.json", backgroundRoot));
    if (!response.ok) throw new Error(`Could not load ${container.dataset.scanDir}/background/index.json (${response.status}).`);
    const index = await response.json();
    const energies = index.E;
    const total = energies.length;
    const cache = new SectionCache(index, backgroundRoot);
 
    // Frame mode, per slide:  data-frame="volume" data-volume="0.99"  → fixed fraction of
    // the section (as plims = ±ε(E, m, c) in Julia; only for E < 0, else as "data").
    // Default "data": p_R from the crossings (SETTINGS.pQuantiles).
    // data-p-range="5" on the slide's div → fixed frame p_R ∈ [−5, 5]
    const pFixed = container.dataset.pRange ? Number(container.dataset.pRange) : null;
    const uC = container.dataset.frame === "volume"
      ? uc(Number(container.dataset.volume ?? 0.99)) : null;
 
    // Frame of energy E: x_R ∈ [x_L, x_R,max], p_R symmetric.
    function targetBounds(E, section) {
      const hi = xMaxOf(E);
      if (pFixed !== null) {
        const dx = SETTINGS.fitMargin * (hi - X1);
        return { y: [X1 - dx, hi + dx], py: [-pFixed, pFixed] };
      }
      if (uC !== null && E < 0) {
        const P = uC * Math.sqrt(2 * MODEL.m2 * -E);
        const dx = SETTINGS.fitMargin * (hi - X1);
        return { y: [X1 - dx, hi + dx], py: [-P, P] };
      }
      const wallP = p2Of(hi, E);                           // ≠ 0 if the wall bounds the region
      const pData = section?.pFrame ?? 2 * p2Of(X1 + (hi - X1) / 2, E);
      const P = Math.max(pData, wallP, 1e-9) * (1 + SETTINGS.fitMargin);
      const dx = SETTINGS.fitMargin * (hi - X1);
      return { y: [X1 - dx, hi + dx], py: [-P, P] };
    }
    let bounds = null;
 
    const view = { zoom: 1, panX: 0, panY: 0 };
    let k = container.dataset.startEnergy
      ? nearest(energies, Number(container.dataset.startEnergy)) : 0;
    let loading = false;
    let frame = 0;
 
    function draw() {
      frame = 0;
      const prepared = prepareCanvas(canvas);
      if (!prepared) return;
      const { context, width, height } = prepared;
      const E = energies[k];
      const section = cache.peek(k);
      const target = targetBounds(E, section);
      if (!bounds) bounds = structuredClone(target);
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
 
      const inset = insets();
      const areaWidth = width - inset.left - inset.right - 48;
      const areaHeight = height - inset.top - inset.bottom - 24;
      // Independent scales for x_R and p_R: their ranges differ by orders of magnitude.
      const scaleY = areaWidth / Math.max(bounds.y[1] - bounds.y[0], 1e-12) * view.zoom;
      const scaleP = areaHeight / Math.max(bounds.py[1] - bounds.py[0], 1e-12) * view.zoom;
      const centerY = (bounds.y[0] + bounds.y[1]) / 2;
      const centerPy = (bounds.py[0] + bounds.py[1]) / 2;
      const middleX = inset.left + (width - inset.left - inset.right) / 2;
      const middleY = inset.top + (height - inset.top - inset.bottom) / 2;
      const sx = y => middleX + view.panX + (y - centerY) * scaleY;
      const sy = py => middleY + view.panY - (py - centerPy) * scaleP;
      const rect = { left: inset.left, right: width - inset.right, top: inset.top, bottom: height - inset.bottom };
 
      if (SETTINGS.grid.show) {
        // The grid uses one spacing per axis: draw y-lines and p-lines with their own scale.
        const toY = X => centerY + (X - middleX - view.panX) / scaleY;
        const toPy = Y => centerPy - (Y - middleY - view.panY) / scaleP;
        drawGrid(context, rect, { sx, sy: () => -1e6, scale: scaleY, toY, toPy: () => 0 });
        drawGrid(context, rect, { sx: () => -1e6, sy, scale: scaleP, toY: () => 0, toPy });
      }
 
      // Crossings: one colour, small points.
      if (section) {
        const size = SETTINGS.pointSize;
        const { points } = section;
        context.fillStyle = SETTINGS.pointColor;
        for (let i = 0; i < points.length; i += 2) {
          context.fillRect(sx(points[i]) - size / 2, sy(points[i + 1]) - size / 2, size, size);
        }
      }
 
      // Section boundary p_L = 0 (cut where it leaves the picture towards the collision).
      const pLimit = 4 * Math.max(Math.abs(bounds.py[0]), Math.abs(bounds.py[1])) / Math.min(view.zoom, 1);
      context.save();
      context.beginPath();
      context.rect(rect.left, 0, rect.right - rect.left, height);
      context.clip();
      context.beginPath();
      sectionBoundary(E, pLimit).forEach((p, i) =>
        (i ? context.lineTo(sx(p.y), sy(p.py)) : context.moveTo(sx(p.y), sy(p.py))));
      context.strokeStyle = SETTINGS.boundary.color;
      context.lineWidth = SETTINGS.boundary.lineWidth;
      context.stroke();
      context.restore();
 
      context.save();
      context.translate(Math.max(0, inset.left - 24), 0);
      drawSectionMapAxes(context, height - inset.bottom + 50, SETTINGS.axisLabels);
      context.restore();
 
      const coarse = !section ? ""
        : (xMaxOf(E) - X1) / section.xStep < 200
          ? " (Coarse in x<sub>R</sub>: the data box is much wider than this section.)"
          : (bounds.py[1] - bounds.py[0]) / section.pStep < 200
            ? " (Coarse in p<sub>R</sub>: the data box is much taller than the frame – p<sub>R</sub> spikes.)"
            : "";
      const thinned = section && section.stored > section.pointCount
        ? ` (${section.pointCount} of ${section.stored} drawn)` : "";
      status.innerHTML = loading
        ? "Loading section…"
        : (section ? `${section.trajectories} orbits, ${section.stored} crossings${thinned}.${coarse} `
          : "No data for this E. ") +
          "Scroll: change E (Shift ×10) · Ctrl + scroll: zoom · drag: pan.";
    }
    const render = () => { if (!frame) frame = requestAnimationFrame(draw); };
 
    function setSection(next) {
      k = clamp(Math.round(next), 0, total - 1);
      slider.value = String(k);
      energyLabel.textContent = `E = ${formatEnergy(energies[k])}`;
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
 
    // Controls.
    slider.min = "0";
    slider.max = String(total - 1);
    slider.step = "1";
    slider.addEventListener("input", () => setSection(Number(slider.value)));
 
    let wheel = 0;
    canvas.addEventListener("wheel", event => {
      event.preventDefault();
      if (event.ctrlKey) {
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
      wheel += event.deltaY || event.deltaX;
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
 
    // Sections are fetched only once the slide is shown.
    let started = false;
    onSlide(canvas, {
      onEnter: () => { if (!started) { started = true; setSection(k); } else render(); },
    });
    energyLabel.textContent = `E = ${formatEnergy(energies[k])}`;
    slider.value = String(k);
    render();
  } catch (error) {
    console.error(error);
    status.textContent = error.message;
  }
}
 
document.querySelectorAll(".tc-scan").forEach(initializeScan);