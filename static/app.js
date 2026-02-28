// --- Simple SVG scatter (no extra libraries) ---
const data = window.__ATHEROSIGNAL_DATA__; // {pc1, pc2, labels, sample_names}

if (data) {
  const svg = document.getElementById("scatter");
  const W = 600, H = 360;

  const pad = { l: 55, r: 18, t: 20, b: 45 };

  const xs = data.pc1;
  const ys = data.pc2;

  const xmin = Math.min(...xs), xmax = Math.max(...xs);
  const ymin = Math.min(...ys), ymax = Math.max(...ys);

  const x = (v) =>
    pad.l + ((v - xmin) / (xmax - xmin + 1e-9)) * (W - pad.l - pad.r);

  const y = (v) =>
    pad.t +
    (1 - (v - ymin) / (ymax - ymin + 1e-9)) * (H - pad.t - pad.b);

  // background
  svg.innerHTML = `
    <rect x="0" y="0" width="${W}" height="${H}" rx="16" ry="16" fill="rgba(255,255,255,0.65)"/>
    <line x1="${pad.l}" y1="${H - pad.b}" x2="${W - pad.r}" y2="${H - pad.b}" stroke="rgba(0,0,0,0.18)"/>
    <line x1="${pad.l}" y1="${pad.t}" x2="${pad.l}" y2="${H - pad.b}" stroke="rgba(0,0,0,0.18)"/>
    <text x="${W / 2}" y="${H - 12}" text-anchor="middle" class="axis">Immune PC1 (Activation Axis)</text>
    <text x="16" y="${H / 2}" text-anchor="middle" transform="rotate(-90 16 ${H / 2})" class="axis">Immune PC2</text>
  `;

  // points
  for (let i = 0; i < xs.length; i++) {
    const cx = x(xs[i]);
    const cy = y(ys[i]);
    const lab = data.labels[i];
    const isHigh = lab === "High";
    const color = isHigh ? "#e11d48" : "#2563eb"; // rose / blue
    const stroke = "rgba(0,0,0,0.35)";
    const name = data.sample_names?.[i] || `S${i + 1}`;

    svg.innerHTML += `
      <g>
        <circle cx="${cx}" cy="${cy}" r="9" fill="${color}" stroke="${stroke}" stroke-width="1.5"></circle>
        <text x="${cx + 10}" y="${cy - 10}" class="pt">${String(name).replace("Delta_", "P")}</text>
      </g>
    `;
  }
}