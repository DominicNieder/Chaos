// =====================================================================================
// Slide "Regular and chaotic motion" (two confined point charges).
//
// Every <canvas class="tc-config-canvas" data-src="...json"> gets one static plot of the
// configuration space (x_L, x_R): the box square [-L1, 0] x [0, L2], the whole trajectory,
// and (dashed) the energy boundary V = E, i.e. x_R - x_L = C/E, if it lies in the square.
// Data: written by export_config_traj (save_config_traj.jl).
// =====================================================================================
(() => {
  const INK = "#e8ebf0", GRID = "#3a404b", ZVC = "#9aa3b2";
  const COLORS = { regular: "#7aa7e0", chaotic: "#e0a15a",      // by JSON label
                   high: "#e0a15a", low: "#7aa7e0" };
  const PERIODIC_COLOR = "#6fcf97";   // all periodic orbits (D.periodic); change here
  const colorOf = D => D.periodic ? PERIODIC_COLOR : (COLORS[D.label] || INK);
  const LINE_ALPHA = 0.55, LINE_WIDTH = 1.0;
  const FONT = "18px sans-serif";
 
  const fmt = x => (x < 0 ? "−" : "") + Math.abs(x).toFixed(3);
 
  function draw(canvas, D) {
    const dpr = window.devicePixelRatio || 1;
    const W = canvas.clientWidth, H = canvas.clientHeight;
    if (!W || !H) return;
    canvas.width = W * dpr; canvas.height = H * dpr;
    const ctx = canvas.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, W, H);
 
    const [[a1, b1], [a2, b2]] = D.boxes;           // x_L in [a1,b1], x_R in [a2,b2]
    const pad = { l: 62, r: 16, t: 16, b: 56 };
    const s = Math.min((W - pad.l - pad.r) / (b1 - a1), (H - pad.t - pad.b) / (b2 - a2));
    const x0 = pad.l + ((W - pad.l - pad.r) - s * (b1 - a1)) / 2;
    const y0 = pad.t + ((H - pad.t - pad.b) - s * (b2 - a2)) / 2;
    const X = v => x0 + (v - a1) * s;
    const Y = v => y0 + (b2 - v) * s;
 
    // ticks + frame
    ctx.font = FONT; ctx.fillStyle = INK; ctx.strokeStyle = GRID; ctx.lineWidth = 1;
    for (const f of [0, 0.5, 1]) {
      const vx = a1 + f * (b1 - a1), vy = a2 + f * (b2 - a2);
      ctx.beginPath(); ctx.moveTo(X(vx), Y(a2)); ctx.lineTo(X(vx), Y(b2)); ctx.stroke();
      ctx.beginPath(); ctx.moveTo(X(a1), Y(vy)); ctx.lineTo(X(b1), Y(vy)); ctx.stroke();
      ctx.textAlign = "center"; ctx.fillText((+vx.toFixed(2)).toString().replace("-", "−"), X(vx), Y(a2) + 22);
      ctx.textAlign = "right";  ctx.fillText((+vy.toFixed(2)).toString(), X(a1) - 8, Y(vy) + 6);
    }
    const label = (sub, x, y) => {             // italic x with a subscript, centred at (x, y)
      ctx.textAlign = "left";
      ctx.font = "italic 20px sans-serif"; const w1 = ctx.measureText("x").width;
      ctx.font = "14px sans-serif";        const w2 = ctx.measureText(sub).width;
      ctx.font = "italic 20px sans-serif"; ctx.fillText("x", x - (w1 + w2) / 2, y);
      ctx.font = "14px sans-serif";        ctx.fillText(sub, x - (w1 + w2) / 2 + w1, y + 5);
    };
    label("L", X((a1 + b1) / 2), H - 10);
    ctx.save(); ctx.translate(X(a1) - 52, Y((a2 + b2) / 2)); ctx.rotate(-Math.PI / 2);
    label("R", 0, 0); ctx.restore();
    ctx.font = FONT;
 
    // energy boundary x_R - x_L = C/E (only drawn where it crosses the square)
    const d = D.C / D.E;
    if (Number.isFinite(d) && d > 0) {
      const xa = Math.max(a1, a2 - d), xb = Math.min(b1, b2 - d);
      if (xa < xb) {
        ctx.save(); ctx.setLineDash([8, 6]); ctx.strokeStyle = ZVC; ctx.lineWidth = 2;
        ctx.beginPath(); ctx.moveTo(X(xa), Y(xa + d)); ctx.lineTo(X(xb), Y(xb + d)); ctx.stroke();
        ctx.restore();
      }
    }
 
    // trajectory
    ctx.save();
    ctx.beginPath(); ctx.rect(X(a1), Y(b2), (b1 - a1) * s, (b2 - a2) * s); ctx.clip();
    ctx.globalAlpha = D.periodic ? 1 : LINE_ALPHA;            // periodic orbit: solid closed curve
    ctx.lineWidth = D.periodic ? 2.5 : LINE_WIDTH; ctx.lineJoin = "round";
    ctx.strokeStyle = colorOf(D);
    ctx.beginPath();
    for (let i = 0; i < D.x1.length; i++) {
      const px = X(D.x1[i]), py = Y(D.x2[i]);
      i ? ctx.lineTo(px, py) : ctx.moveTo(px, py);
    }
    ctx.stroke(); ctx.restore();
 
    ctx.strokeStyle = INK; ctx.lineWidth = 2;
    ctx.strokeRect(X(a1), Y(b2), (b1 - a1) * s, (b2 - a2) * s);
  }
 
  function setup(canvas) {
    const cap = canvas.closest("figure")?.querySelector("figcaption");
    if (cap) cap.textContent = "Loading…";
    fetch(canvas.dataset.src)
      .then(r => { if (!r.ok) throw new Error(r.status + " " + canvas.dataset.src); return r.json(); })
      .then(D => {
        if (cap) {
          cap.textContent = D.periodic
            ? `period ${D.prime} orbit (${D.stability}), E = ${fmt(D.E)}, T = ${D.T.toFixed(3)}`
            : `${D.label}, E = ${fmt(D.E)}`;
          cap.style.color = colorOf(D);
        }
        const redraw = () => draw(canvas, D);
        new ResizeObserver(redraw).observe(canvas);
        if (window.Reveal) Reveal.on("slidechanged", redraw);   // canvas has size only when shown
        redraw();
      })
      .catch(err => { if (cap) cap.textContent = "Data not found: " + canvas.dataset.src; console.error(err); });
  }
 
  const init = () => document.querySelectorAll("canvas.tc-config-canvas").forEach(setup);
  document.readyState === "loading" ? document.addEventListener("DOMContentLoaded", init) : init();
})();
 