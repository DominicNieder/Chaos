export const AXIS_COLORS = Object.freeze({
  x: "#ff7b72",
  y: "#7ee787",
  py: "#79c0ff",
});
 
function drawAxisArrows(context, height, axes) {
  const origin = { x: 28, y: height - 58 };
  for (const axis of axes) {
    const length = Math.hypot(axis.direction.x, axis.direction.y);
    if (length < 0.08) continue;
 
    const dx = axis.direction.x / length * 36;
    const dy = -axis.direction.y / length * 36;
    const endX = origin.x + dx;
    const endY = origin.y + dy;
    const angle = Math.atan2(dy, dx);
    const headLength = 8;
 
    context.beginPath();
    context.moveTo(origin.x, origin.y);
    context.lineTo(endX, endY);
    context.strokeStyle = axis.color;
    context.lineWidth = 3.5;
    context.lineCap = "round";
    context.stroke();
 
    context.beginPath();
    context.moveTo(endX, endY);
    context.lineTo(
      endX - headLength * Math.cos(angle - Math.PI / 6),
      endY - headLength * Math.sin(angle - Math.PI / 6),
    );
    context.lineTo(
      endX - headLength * Math.cos(angle + Math.PI / 6),
      endY - headLength * Math.sin(angle + Math.PI / 6),
    );
    context.closePath();
    context.fillStyle = axis.color;
    context.fill();
    // "x_R" draws x with a subscript R (Unicode has no subscript L or R).
    const [base, sub] = axis.label.split("_");
    context.font = "bold 14px sans-serif";
    context.fillText(base, endX + 5, endY - 4);
    if (sub) {
      const offset = context.measureText(base).width;
      context.font = "bold 10px sans-serif";
      context.fillText(sub, endX + 5 + offset + 1, endY);
    }
  }
}
 
// `labels` is optional: without it the axes are called x, y, pᵧ (slides 1–3).
// The potential slide passes { z: "V" } because its third axis is the potential.
export function drawCameraAxes(context, height, camera, labels = {}) {
  const { x = "x", y = "y", z = "pᵧ" } = labels;
  const cosAzimuth = Math.cos(camera.azimuth);
  const sinAzimuth = Math.sin(camera.azimuth);
  const cosElevation = Math.cos(camera.elevation);
  const sinElevation = Math.sin(camera.elevation);
  drawAxisArrows(context, height, [
    { direction: { x: cosAzimuth, y: sinAzimuth * cosElevation }, label: x, color: AXIS_COLORS.x },
    { direction: { x: -sinAzimuth, y: cosAzimuth * cosElevation }, label: y, color: AXIS_COLORS.y },
    { direction: { x: 0, y: -sinElevation }, label: z, color: AXIS_COLORS.py },
  ]);
}
 
// `labels` is optional: without it the axes are called y, pᵧ (Hénon–Heiles).
// The two-charge scan passes { x: "x₂", y: "p₂" }.
export function drawSectionMapAxes(context, height, labels = {}) {
  const { x = "y", y = "pᵧ" } = labels;
  drawAxisArrows(context, height, [
    { direction: { x: 1, y: 0 }, label: x, color: AXIS_COLORS.y },
    { direction: { x: 0, y: 1 }, label: y, color: AXIS_COLORS.py },
  ]);
}
 