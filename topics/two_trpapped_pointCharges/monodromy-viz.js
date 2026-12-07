import { insetsFor, onSlide, revealScale, whenReveal } from "./hh-scene.js";

const ORBITS = ["A", "B", "C"];
const COLORS = { A: "#e07a7a", B: "#3f86c6", C: "#d4ad55" };
const TEXT_COLOR = "#e8ebf0";
const GRID_COLOR = "rgba(201, 211, 227, 0.2)";
const TICK_FONT = "12px sans-serif";

const dataUrl = orbit =>
  new URL(`../../data/henon-heiles/presentation/monodromy/orbit_${orbit}_lyapunov.json`, import.meta.url);

function niceStep(value) {
  const magnitude = 10 ** Math.floor(Math.log10(value));
  return [1, 2, 5, 10].map(factor => factor * magnitude)
    .find(step => step >= value * (1 - 1e-9));
}

function formatTick(value, step) {
  const digits = Math.max(0, Math.ceil(-Math.log10(step)));
  let text = value.toFixed(digits);
  if (text.includes(".")) text = text.replace(/0+$/, "").replace(/\.$/, "");
  if (/^-0$/.test(text)) text = "0";
  return text.replace("-", "−");
}

function drawLabel(context, text, x, y) {
  context.font = "italic 17px serif";
  context.textAlign = "center";
  context.textBaseline = "middle";
  context.fillStyle = TEXT_COLOR;
  context.fillText(text, x, y);
}

function validateData(data, orbit) {
  if (!Array.isArray(data?.series)) throw new Error(`Orbit ${orbit}: Lyapunov data has no series array.`);
  const series = data.series.find(item => item.label === "lambda" || item.label === "alpha");
  if (!series || !Array.isArray(series.x) || !Array.isArray(series.y) ||
      series.x.length === 0 || series.x.length !== series.y.length ||
      !series.x.every(Number.isFinite) || !series.y.every(Number.isFinite)) {
    throw new Error(`Orbit ${orbit}: Lyapunov exponent series is missing or invalid.`);
  }
  return { orbit, x: series.x, y: series.y };
}

async function loadData(orbit) {
  const response = await fetch(dataUrl(orbit));
  if (!response.ok) throw new Error(`Could not load Orbit ${orbit} Lyapunov data (${response.status}).`);
  return validateData(await response.json(), orbit);
}

function prepareCanvas(canvas) {
  const width = canvas.clientWidth;
  const height = canvas.clientHeight;
  if (!width || !height) return null;
  const ratio = Math.min((window.devicePixelRatio || 1) * revealScale(), 3);
  const pixelWidth = Math.round(width * ratio);
  const pixelHeight = Math.round(height * ratio);
  if (canvas.width !== pixelWidth || canvas.height !== pixelHeight) {
    canvas.width = pixelWidth;
    canvas.height = pixelHeight;
  }
  const context = canvas.getContext("2d");
  context.setTransform(ratio, 0, 0, ratio, 0, 0);
  context.clearRect(0, 0, width, height);
  return { context, width, height };
}

function drawPanel(context, plot, data, bounds, showXLabel) {
  const { xMin, xMax, yMin, yMax, xStep, yStep } = bounds;
  const mapX = value => plot.left + (value - xMin) * plot.width / (xMax - xMin);
  const mapY = value => plot.top + plot.height - (value - yMin) * plot.height / (yMax - yMin);

  context.save();
  context.font = TICK_FONT;
  context.textAlign = "center";
  context.textBaseline = "middle";
  context.lineWidth = 1;
  context.strokeStyle = GRID_COLOR;
  context.fillStyle = TEXT_COLOR;
  for (let tick = Math.ceil(xMin / xStep) * xStep; tick <= xMax; tick += xStep) {
    const x = mapX(tick);
    context.beginPath();
    context.moveTo(x, plot.top);
    context.lineTo(x, plot.top + plot.height);
    context.stroke();
    context.fillText(formatTick(tick, xStep), x, plot.top + plot.height + 12);
  }

  context.textAlign = "right";
  for (let tick = Math.ceil(yMin / yStep) * yStep; tick <= yMax; tick += yStep) {
    const y = mapY(tick);
    context.beginPath();
    context.moveTo(plot.left, y);
    context.lineTo(plot.left + plot.width, y);
    context.stroke();
    context.fillText(formatTick(tick, yStep), plot.left - 7, y);
  }

  context.strokeStyle = TEXT_COLOR;
  context.lineWidth = 1.2;
  context.strokeRect(plot.left, plot.top, plot.width, plot.height);
  const zeroY = mapY(0);
  if (zeroY >= plot.top && zeroY <= plot.top + plot.height) {
    context.beginPath();
    context.moveTo(plot.left, zeroY);
    context.lineTo(plot.left + plot.width, zeroY);
    context.strokeStyle = "rgba(232, 235, 240, 0.55)";
    context.stroke();
  }

  context.save();
  context.beginPath();
  context.rect(plot.left, plot.top, plot.width, plot.height);
  context.clip();
  context.beginPath();
  for (let index = 0; index < data.x.length; index += 1) {
    const x = mapX(data.x[index]);
    const y = mapY(data.y[index]);
    if (index === 0) context.moveTo(x, y);
    else context.lineTo(x, y);
  }
  context.strokeStyle = COLORS[data.orbit];
  context.lineWidth = 2;
  context.stroke();
  context.restore();

  context.font = "bold 14px sans-serif";
  context.textAlign = "left";
  context.textBaseline = "bottom";
  context.fillStyle = TEXT_COLOR;
  context.fillText(`Orbit ${data.orbit}`, plot.left, plot.top - 4);
  context.save();
  context.translate(plot.left - 34, plot.top + plot.height / 2);
  context.rotate(-Math.PI / 2);
  drawLabel(context, "λ", 0, 0);
  context.restore();
  if (showXLabel) drawLabel(context, "E", plot.left + plot.width / 2, plot.top + plot.height + 30);
  context.restore();
}

function draw(context, width, height, inset, datasets) {
  const allX = datasets.flatMap(data => data.x);
  const allY = datasets.flatMap(data => data.y);
  const xDataMin = Math.min(...allX);
  const xDataMax = Math.max(...allX);
  const yDataMin = Math.min(...allY);
  const yDataMax = Math.max(...allY);
  const xPadding = (xDataMax - xDataMin) * 0.04 || 0.1;
  const yPadding = (yDataMax - yDataMin) * 0.08 || Math.max(Math.abs(yDataMin) * 0.08, 0.05);
  const xMin = xDataMin - xPadding;
  const xMax = xDataMax + xPadding;
  const yMin = yDataMin - yPadding;
  const yMax = yDataMax + yPadding;
  const bounds = {
    xMin, xMax, yMin, yMax,
    xStep: niceStep((xMax - xMin) / 5),
    yStep: niceStep((yMax - yMin) / 4),
  };
  const left = inset.left + 42;
  const plotWidth = width - left - inset.right - 12;
  const top = inset.top + 16;
  const bottom = height - inset.bottom - 42;
  const gap = 12;
  const panelHeight = (bottom - top - gap * (datasets.length - 1)) / datasets.length;
  if (plotWidth < 100 || panelHeight < 70) return;

  datasets.forEach((data, index) => {
    const panelTop = top + index * (panelHeight + gap);
    drawPanel(context, {
      left,
      top: panelTop + 18,
      width: plotWidth,
      height: panelHeight - 52,
    }, data, bounds, index === datasets.length - 1);
  });
}

function initializeMonodromy(canvas) {
  const container = canvas.closest(".hh-viz");
  const status = container?.querySelector(".hh-monodromy-status");
  if (!status) return;
  const insets = insetsFor(container);
  let datasets = null;
  let loading = null;
  let frame = 0;

  function render() {
    frame = 0;
    if (!datasets) return;
    const prepared = prepareCanvas(canvas);
    if (!prepared) return;
    draw(prepared.context, prepared.width, prepared.height, insets(), datasets);
  }
  const scheduleRender = () => {
    if (!frame) frame = requestAnimationFrame(render);
  };
  const load = () => {
    loading ??= Promise.all(ORBITS.map(loadData)).then(loaded => {
      datasets = loaded;
      status.textContent = "Lyapunov exponents per unit time for orbits A, B, and C.";
      scheduleRender();
    }).catch(error => {
      console.error(error);
      status.textContent = error.message;
      loading = null;
    });
  };

  new ResizeObserver(scheduleRender).observe(container);
  whenReveal().then(reveal => reveal?.on("resize", scheduleRender));
  onSlide(canvas, { onEnter: load });
}

document.querySelectorAll("canvas.hh-lyapunov-plot").forEach(initializeMonodromy);
