// Time evolution of the two boxed charges.
//   left : x_L(t), x_R(t) with box walls at -L, 0, +L
//   right: configuration space (x_L, x_R), box outline and energy boundary
//
// Markup:  <div class="tc-traj" data-traj-src="path/to/<name>.json"> … </div>
// (see the slide snippet). Data come from save_trajectory.jl.

(() => {
  const COL_L = "#5aa9e6";       // particle in the left box
  const COL_R = "#f28e2b";       // particle in the right box
  const SPEED = 2.0;             // simulation time units per second of playback
  const TRAIL = 4.0;             // time window of the bright trail in config space

  const lowerBound = (a, v) => { let lo = 0, hi = a.length; while (lo < hi) { const m = (lo + hi) >> 1; a[m] < v ? lo = m + 1 : hi = m; } return lo; };

  function fitCanvas(cv) {
    const dpr = window.devicePixelRatio || 1, r = cv.getBoundingClientRect();
    const w = Math.max(1, Math.round(r.width * dpr)), h = Math.max(1, Math.round(r.height * dpr));
    if (cv.width !== w || cv.height !== h) { cv.width = w; cv.height = h; }
    const ctx = cv.getContext("2d"); ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    return { ctx, w: r.width, h: r.height };
  }

  // label with an optional subscript: "x_L"
  function label(ctx, txt, x, y, align = "center") {
    const [b, s] = txt.split("_"), fs = parseFloat(ctx.font);
    const wb = ctx.measureText(b).width;
    ctx.save(); ctx.font = `${0.7 * fs}px ${ctx.font.split("px ")[1]}`;
    const ws = s ? ctx.measureText(s).width : 0; ctx.restore();
    let x0 = align === "center" ? x - (wb + ws) / 2 : align === "right" ? x - wb - ws : x;
    ctx.textAlign = "left"; ctx.fillText(b, x0, y);
    if (s) { ctx.save(); ctx.font = `${0.7 * fs}px ${ctx.font.split("px ")[1]}`; ctx.fillText(s, x0 + wb, y + 0.3 * fs); ctx.restore(); }
  }

  function ticks(lo, hi, n = 5) {
    const step0 = (hi - lo) / n, mag = 10 ** Math.floor(Math.log10(step0));
    const step = [1, 2, 5, 10].map(k => k * mag).find(s => s >= step0);
    const out = []; for (let v = Math.ceil(lo / step) * step; v <= hi + 1e-9; v += step) out.push(+v.toFixed(10));
    return out;
  }

  function setup(root) {
    const cvT = root.querySelector(".tc-traj-time"), cvC = root.querySelector(".tc-traj-config");
    const slider = root.querySelector(".tc-traj-slider"), out = root.querySelector(".tc-traj-value");
    const btn = root.querySelector(".tc-traj-play"), status = root.querySelector(".tc-traj-status");
    let D = null, tNow = 0, playing = false, last = null, raf = null;

    fetch(root.dataset.trajSrc).then(r => { if (!r.ok) throw new Error(r.status); return r.json(); })
      .then(d => {
        D = d; D.tmax = d.t[d.t.length - 1];
        slider.max = D.tmax; slider.step = D.tmax / 2000;
        status.textContent = `E = ${(+d.E).toPrecision(4)},  C = ${d.C}`;
        draw();
      })
      .catch(e => { status.textContent = `Could not load ${root.dataset.trajSrc} (${e.message})`; });

    function drawTime() {
      const { ctx, w, h } = fitCanvas(cvT), ink = getComputedStyle(root).color;
      const m = { l: 56, r: 12, t: 12, b: 44 }, pw = w - m.l - m.r, ph = h - m.t - m.b;
      const [b1, b2] = D.boxes, ylo = b1[0], yhi = b2[1], pad = 0.06 * (yhi - ylo);
      const X = t => m.l + pw * t / D.tmax, Y = x => m.t + ph * (1 - (x - ylo + pad) / (yhi - ylo + 2 * pad));
      ctx.clearRect(0, 0, w, h); ctx.font = "15px sans-serif"; ctx.fillStyle = ink; ctx.strokeStyle = ink;

      // walls at -L, 0, +L
      ctx.lineWidth = 2.5;
      for (const yw of [b1[0], 0, b2[1]]) { ctx.beginPath(); ctx.moveTo(m.l, Y(yw)); ctx.lineTo(m.l + pw, Y(yw)); ctx.stroke(); }
      // axes + ticks
      ctx.lineWidth = 1; ctx.globalAlpha = 0.6;
      ctx.beginPath(); ctx.moveTo(m.l, m.t); ctx.lineTo(m.l, m.t + ph); ctx.lineTo(m.l + pw, m.t + ph); ctx.stroke();
      ctx.globalAlpha = 1; ctx.textBaseline = "top";
      for (const tk of ticks(0, D.tmax)) label(ctx, String(tk), X(tk), m.t + ph + 6);
      ctx.textBaseline = "middle";
      for (const [v, s] of [[b1[0], "\u2212L"], [0, "0"], [b2[1], "L"]]) label(ctx, s, m.l - 8, Y(v), "right");
      ctx.textBaseline = "alphabetic"; label(ctx, "t", m.l + pw / 2, h - 4);
      ctx.save(); ctx.translate(16, m.t + ph / 2); ctx.rotate(-Math.PI / 2); label(ctx, "x", 0, 0); ctx.restore();

      // x_L(t), x_R(t): faint full curve, bright up to tNow, cursor
      const k = lowerBound(D.t, tNow);
      for (const [arr, col] of [[D.x1, COL_L], [D.x2, COL_R]]) {
        for (const [a, b, alpha] of [[0, D.t.length, 0.18], [0, k + 1, 1]]) {
          ctx.globalAlpha = alpha; ctx.strokeStyle = col; ctx.lineWidth = 2; ctx.beginPath();
          for (let i = a; i < Math.min(b, D.t.length); i++) { const px = X(D.t[i]), py = Y(arr[i]); i === a ? ctx.moveTo(px, py) : ctx.lineTo(px, py); }
          ctx.stroke();
        }
        ctx.globalAlpha = 1; ctx.fillStyle = col; ctx.beginPath();
        ctx.arc(X(D.t[Math.min(k, D.t.length - 1)]), Y(arr[Math.min(k, D.t.length - 1)]), 5, 0, 2 * Math.PI); ctx.fill();
      }
      ctx.strokeStyle = ink; ctx.globalAlpha = 0.35; ctx.setLineDash([4, 4]);
      ctx.beginPath(); ctx.moveTo(X(tNow), m.t); ctx.lineTo(X(tNow), m.t + ph); ctx.stroke();
      ctx.setLineDash([]); ctx.globalAlpha = 1;
    }

    function drawConfig() {
      const { ctx, w, h } = fitCanvas(cvC), ink = getComputedStyle(root).color;
      const m = { l: 56, r: 16, t: 12, b: 44 };
      const [b1, b2] = D.boxes, side = Math.min(w - m.l - m.r, h - m.t - m.b);
      const ox = m.l + (w - m.l - m.r - side) / 2, oy = m.t;
      const X = x => ox + side * (x - b1[0]) / (b1[1] - b1[0]);
      const Y = y => oy + side * (1 - (y - b2[0]) / (b2[1] - b2[0]));
      ctx.clearRect(0, 0, w, h); ctx.font = "15px sans-serif"; ctx.fillStyle = ink; ctx.strokeStyle = ink;

      // accessible region for C<0, E<0:  x_R - x_L <= C/E  (where V = E)
      if (D.C < 0 && D.E < 0) {
        const d = D.C / D.E;
        ctx.save(); ctx.beginPath(); ctx.rect(ox, oy, side, side); ctx.clip();
        ctx.setLineDash([6, 5]); ctx.globalAlpha = 0.7; ctx.lineWidth = 1.5;
        ctx.beginPath(); ctx.moveTo(X(b1[0]), Y(b1[0] + d)); ctx.lineTo(X(b1[1]), Y(b1[1] + d)); ctx.stroke();
        ctx.restore();
      }
      // box  [-L1,0] x [0,L2]
      ctx.lineWidth = 2.5; ctx.strokeRect(ox, oy, side, side);
      // tick labels
      ctx.textBaseline = "top";
      for (const [v, s] of [[b1[0], "\u2212L"], [b1[1], "0"]]) label(ctx, s, X(v), oy + side + 6);
      ctx.textBaseline = "middle";
      for (const [v, s] of [[b2[0], "0"], [b2[1], "L"]]) label(ctx, s, ox - 8, Y(v), "right");
      ctx.textBaseline = "alphabetic"; label(ctx, "x_L", ox + side / 2, h - 4);
      ctx.save(); ctx.translate(ox - 30, oy + side / 2); ctx.rotate(-Math.PI / 2); label(ctx, "x_R", 0, 0); ctx.restore();

      // full path faint, last TRAIL time units bright, current point
      const k = Math.min(lowerBound(D.t, tNow), D.t.length - 1), k0 = lowerBound(D.t, tNow - TRAIL);
      ctx.strokeStyle = ink; ctx.lineWidth = 1; ctx.globalAlpha = 0.15; ctx.beginPath();
      for (let i = 0; i <= k; i++) { const px = X(D.x1[i]), py = Y(D.x2[i]); i ? ctx.lineTo(px, py) : ctx.moveTo(px, py); }
      ctx.stroke();
      ctx.globalAlpha = 1; ctx.lineWidth = 2; ctx.strokeStyle = ink;
      ctx.beginPath();
      for (let i = k0; i <= k; i++) { const px = X(D.x1[i]), py = Y(D.x2[i]); i === k0 ? ctx.moveTo(px, py) : ctx.lineTo(px, py); }
      ctx.stroke();
      // projections of the point onto the axes in the particle colours
      const px = X(D.x1[k]), py = Y(D.x2[k]);
      ctx.fillStyle = COL_L; ctx.fillRect(px - 2, oy + side - 8, 4, 8);
      ctx.fillStyle = COL_R; ctx.fillRect(ox, py - 2, 8, 4);
      ctx.fillStyle = ink; ctx.beginPath(); ctx.arc(px, py, 5, 0, 2 * Math.PI); ctx.fill();
    }

    function draw() {
      if (!D) return;
      drawTime(); drawConfig();
      slider.value = tNow; out.textContent = `t = ${tNow.toFixed(2)}`;
    }

    function step(ts) {
      if (!playing) return;
      if (last !== null) tNow += SPEED * (ts - last) / 1000;
      last = ts;
      if (tNow >= D.tmax) { tNow = D.tmax; setPlaying(false); }
      draw(); raf = requestAnimationFrame(step);
    }
    function setPlaying(on) {
      if (!D) return;
      playing = on; btn.textContent = on ? "\u275a\u275a" : "\u25b6"; btn.setAttribute("aria-label", on ? "Pause" : "Play");
      if (on) { if (tNow >= D.tmax) tNow = 0; last = null; raf = requestAnimationFrame(step); }
      else if (raf) cancelAnimationFrame(raf);
    }

    btn.addEventListener("click", () => setPlaying(!playing));
    slider.addEventListener("input", () => { setPlaying(false); tNow = +slider.value; draw(); });
    new ResizeObserver(draw).observe(root);
    // pause when the slide is left
    if (window.Reveal) Reveal.on("slidechanged", e => { if (!e.currentSlide.contains(root)) setPlaying(false); });
  }

  const init = () => document.querySelectorAll(".tc-traj").forEach(setup);
  document.readyState === "loading" ? document.addEventListener("DOMContentLoaded", init) : init();
})();
