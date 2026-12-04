import { insetsFor, onSlide, revealScale, whenReveal } from "./hh-scene.js";

const DATA_URL = new URL("../../data/henon-heiles/presentation/monodromy/orbit_A_eigs.json", import.meta.url);
const SERIES = [
  { key: "real1", color: "#e07a7a", dashed: false },
  { key: "imag1", color: "#e07a7a", dashed: true },
  { key: "real2", color: "#3f86c6", dashed: false },
  { key: "imag2", color: "#3f86c6", dashed: true },
];
const TEXT_COLOR = "#e8ebf0";
const GRID_COLOR = "rgba(201, 211, 227, 0.2)";
const FONT = "15px sans-serif";

function niceStep(value) {
  const magnitude = 10 ** Math.floor(Math.log10(value));
  return [1, 2, 5, 10].map(factor => factor * magnitude)
    .find(step => step >= value * (1 - 1e-9));
}

function formatTick(value, step) {
  const digits = Math.max(0, Math.ceil(-Math.log10(step)));
  const text = value.toFixed(digits);
  return text.includes(".") ? text.replace(/0+$/, "").replace(/\.$/, "") : text;
}

function validateData(data) {
  if (!Array.isArray(data?.series)) throw new Error("Monodromy data has no series array.");
  for (const { key } of SERIES) {
    const series = data.series.find(item => item.label === key);
    if (!series || !Array.isArray(series.x) || !Array.isArray(series.y) ||
        series.x.length === 0 || series.x.length !== series.y.length ||
        !series.x.every(Number.isFinite) || !series.y.every(Number.isFinite)) {
      throw new Error(`Monodromy data series "${key}" is missing or invalid.`);
    }
  }
  return data;
}

async function loadData() {
  const response = await fetch(DATA_URL);
  if (!response.ok) throw new Error(`Could not load Orbit A eigenvalues (${response.status}).`);
  return validateData(await response.json());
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

function draw(context, plot, data) {
  const allX = data.series.flatMap(series => series.x);
  const allY = data.series.flatMap(series => series.y);
  const xDataMin = Math.min(...allX);
  const xDataMax = Math.max(...allX);
  const yDataMin = Math.min(...allY);
  const yDataMax = Math.max(...allY);
  const xPadding = (xDataMax - xDataMin) * 0.04;
  const yPadding = (yDataMax - yDataMin) * 0.06;
  const xMin = xDataMin - xPadding;
  const xMax = xDataMax + xPadding;
  const yMin = yDataMin - yPadding;
  const yMax = yDataMax + yPadding;
  const xStep = niceStep((xMax - xMin) / 5);
  const yStep = niceStep((yMax - yMin) / 5);
  const mapX = value => plot.left + (value - xMin) * plot.width / (xMax - xMin);
  const mapY = value => plot.top + plot.height - (value - yMin) * plot.height / (yMax - yMin);

  context.save();
  context.font = FONT;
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
    context.fillText(formatTick(tick, xStep), x, plot.top + plot.height + 18);
  }

  context.textAlign = "right";
  for (let tick = Math.ceil(yMin / yStep) * yStep; tick <= yMax; tick += yStep) {
    const y = mapY(tick);
    context.beginPath();
    context.moveTo(plot.left, y);
    context.lineTo(plot.left + plot.width, y);
    context.stroke();
    context.fillText(formatTick(tick, yStep), plot.left - 10, y);
  }

  context.strokeStyle = TEXT_COLOR;
  context.lineWidth = 1.5;
  context.strokeRect(plot.left, plot.top, plot.width, plot.height);

  const zeroY = mapY(0);
  if (zeroY >= plot.top && zeroY <= plot.top + plot.height) {
    context.beginPath();
    context.moveTo(plot.left, zeroY);
    context.lineTo(plot.left + plot.width, zeroY);
    context.strokeStyle = "rgba(232, 235, 240, 0.55)";
    context.lineWidth = 1.2;
    context.stroke();
  }

  context.save();
  context.beginPath();
  context.rect(plot.left, plot.top, plot.width, plot.height);
  context.clip();
  for (const style of SERIES) {
    const series = data.series.find(item => item.label === style.key);
    context.beginPath();
    for (let i = 0; i < series.x.length; i += 1) {
      const x = mapX(series.x[i]);
      const y = mapY(series.y[i]);
      if (i === 0) context.moveTo(x, y);
      else context.lineTo(x, y);
    }
    context.strokeStyle = style.color;
    context.lineWidth = 2;
    context.setLineDash(style.dashed ? [7, 5] : []);
    context.stroke();
  }
  context.restore();
  context.setLineDash([]);

  context.font = "italic 17px sans-serif";
  context.textAlign = "center";
  context.textBaseline = "top";
  context.fillText("E [C/L]", plot.left + plot.width / 2, plot.top + plot.height + 42);
  context.save();
  context.translate(plot.left - 64, plot.top + plot.height / 2);
  context.rotate(-Math.PI / 2);
  context.textBaseline = "top";
  context.fillText("Re(α), Im(α)", 0, 0);
  context.restore();
  context.restore();
}

function initializeMonodromy() {
  const canvas = document.querySelector("#hh-monodromy-plot");
  const status = document.querySelector("#hh-monodromy-status");
  if (!canvas || !status) return;
  const container = canvas.closest(".hh-viz");
  const insets = insetsFor(container);
  let data = null;
  let frame = 0;

  function render() {
    frame = 0;
    if (!data) return;
    const prepared = prepareCanvas(canvas);
    if (!prepared) return;
    const { context, width, height } = prepared;
    const inset = insets();
    const plot = {
      left: inset.left + 76,
      top: inset.top + 18,
      width: width - inset.left - inset.right - 100,
      height: height - inset.top - inset.bottom - 100,
    };
    if (plot.width < 80 || plot.height < 80) return;
    draw(context, plot, data);
  }
  const scheduleRender = () => {
    if (!frame) frame = requestAnimationFrame(render);
  };
  const load = () => {
    if (data) return;
    loadData().then(loaded => {
      data = loaded;
      status.textContent = "Orbit A monodromy eigenvalues.";
      scheduleRender();
    }).catch(error => {
      console.error(error);
      status.textContent = error.message;
    });
  };

  new ResizeObserver(scheduleRender).observe(container);
  whenReveal().then(reveal => reveal?.on("resize", scheduleRender));
  onSlide(canvas, { onEnter: load });
}

initializeMonodromy();
