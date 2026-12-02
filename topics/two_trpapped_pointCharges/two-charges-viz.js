// two-charge-viz.js — figure for the slide "Two confined point charges".
// Draws the boxes with the two charges into <svg class="tc-svg">.
// Edit LABELS (texts) and SETTINGS (numbers) below — nothing else needs changing.
// Colours and line widths: the <style> block of the slide in the .qmd (classes tc-…).
 
// ---- 1. Labels ---------------------------------------------------------------------
// Plain text / Unicode.
const LABELS = {
  // Main axis
  wallOuterLeft:  "∂ℬ(1L) = −L − δ/2",
  origin:         "0",
  wallOuterRight: "∂ℬ(2R) = +L + δ/2",
  xAxis:          "x",
  // Magnified inset around x = 0
  insetWallLeft:  "∂ℬ(2L) = −δ/2",
  insetOrigin:    "0",
  insetWallRight: "∂ℬ(1R) = +δ/2",
  insetNote:      "δ/L = 10⁻⁸",
};
 
// ---- 2. Numbers --------------------------------------------------------------------
const SETTINGS = {
  // Charge positions, as a fraction of L (−1 = left wall, 0 = centre, +1 = right wall)
  negativeAt: -0.04,
  positiveAt: 0.53,
};
 
// ---- 3. Drawing (no need to edit below) --------------------------------------------
const NS = "http://www.w3.org/2000/svg";
const svg = document.querySelector("#tc-viz .tc-svg");
 
function add(parent, tag, attrs = {}, text) {
  const node = document.createElementNS(NS, tag);
  for (const [k, v] of Object.entries(attrs)) node.setAttribute(k, v);
  if (text !== undefined) node.textContent = text;
  parent.appendChild(node);
  return node;
}
 
function charge(parent, cx, cy, sign) {
  add(parent, "circle", { class: sign < 0 ? "tc-neg" : "tc-pos", cx, cy, r: 14 });
  add(parent, "text", { class: "tc-sign", x: cx, y: cy + 1 }, sign < 0 ? "−" : "+");
}
 
// External tangent lines between two circles (guides from the magnifier to the inset).
function tangents(a, b) {
  const dx = b.cx - a.cx, dy = b.cy - a.cy, d = Math.hypot(dx, dy);
  const th = Math.atan2(dy, dx), al = Math.acos((a.r - b.r) / d);
  return [th + al, th - al].map(phi => ({
    x1: a.cx + a.r * Math.cos(phi), y1: a.cy + a.r * Math.sin(phi),
    x2: b.cx + b.r * Math.cos(phi), y2: b.cy + b.r * Math.sin(phi),
  }));
}
 
// Main axis with the outer walls and the walls at x = 0 (viewBox 900 × 600)
const ax = { y: 200, x0: 450, L: 340 };
const X = f => ax.x0 + f * ax.L;
const lens = { cx: ax.x0, cy: ax.y, r: 46 };
const inset = { cx: 270, cy: 410, r: 110 };
 
add(svg, "line", { class: "tc-axis", x1: X(-1) - 40, y1: ax.y, x2: X(1) + 50, y2: ax.y });
for (const f of [-1, 0, 1]) {
  add(svg, "line", { class: "tc-wall", x1: X(f), y1: ax.y - 36, x2: X(f), y2: ax.y + 36 });
}
add(svg, "text", { class: "tc-label", x: X(-1), y: ax.y + 66 }, LABELS.wallOuterLeft);
add(svg, "text", { class: "tc-label", x: X(0), y: ax.y + 66 }, LABELS.origin);
add(svg, "text", { class: "tc-label", x: X(1), y: ax.y + 66 }, LABELS.wallOuterRight);
add(svg, "text", { class: "tc-label tc-axis-name", x: X(1) + 62, y: ax.y + 7 }, LABELS.xAxis);
charge(svg, X(SETTINGS.negativeAt), ax.y, -1);
charge(svg, X(SETTINGS.positiveAt), ax.y, +1);
 
// Magnifier and inset
for (const t of tangents(lens, inset)) add(svg, "line", { class: "tc-guide", ...t });
add(svg, "circle", { class: "tc-lens", ...lens });
add(svg, "circle", { class: "tc-lens", ...inset });
 
const w = 44;  // half distance of the inner walls in the inset
add(svg, "line", { class: "tc-axis", x1: inset.cx - 95, y1: inset.cy, x2: inset.cx + 95, y2: inset.cy });
add(svg, "line", { class: "tc-wall", x1: inset.cx - w, y1: inset.cy - 40, x2: inset.cx - w, y2: inset.cy + 40 });
add(svg, "line", { class: "tc-wall", x1: inset.cx + w, y1: inset.cy - 40, x2: inset.cx + w, y2: inset.cy + 40 });
add(svg, "line", { class: "tc-tick", x1: inset.cx, y1: inset.cy - 12, x2: inset.cx, y2: inset.cy + 12 });
add(svg, "text", { class: "tc-small", x: inset.cx, y: inset.cy + 36 }, LABELS.insetOrigin);
charge(svg, inset.cx - w - 16, inset.cy, -1);
add(svg, "text", { class: "tc-small", x: inset.cx - 10, y: inset.cy + inset.r + 32, "text-anchor": "end" }, LABELS.insetWallLeft);
add(svg, "text", { class: "tc-small", x: inset.cx + 10, y: inset.cy + inset.r + 32, "text-anchor": "start" }, LABELS.insetWallRight);
add(svg, "text", { class: "tc-small", x: inset.cx, y: inset.cy + inset.r + 62 }, LABELS.insetNote);
 