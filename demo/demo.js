"use strict";

const byId = (id) => document.getElementById(id);
const spectrumA = byId("spectrum-a");
const spectrumB = byId("spectrum-b");
const statusMessage = byId("status");
const results = byId("results");

function compare() {
  results.hidden = true;
  byId("plot").hidden = true;
  if (typeof globalThis.moonspecCompare !== "function") {
    statusMessage.textContent = "MoonSpec is missing. Build moonspec.js using the demo README.";
    return;
  }
  const scores = globalThis.moonspecCompare(spectrumA.value, spectrumB.value);
  statusMessage.textContent = scores.error ?? "";
  if (scores.error) return;
  for (const key of ["cosine", "modifiedCosine", "spectralEntropy"]) {
    byId(key).textContent = scores[key].toFixed(6);
  }
  drawMirror(scores);
  results.hidden = false;
}

byId("comparison").addEventListener("submit", (event) => {
  event.preventDefault();
  compare();
});

function drawMirror({ query, reference, pairs, matched, delta, tolerance }) {
  const sides = [query, reference];
  const kinds = sides.map(peaks => peaks.map(() => "unmatched"));
  for (const [i, j, kind] of pairs) {
    kinds[0][i] = kinds[1][j] = kind;
  }
  let low = Infinity, high = -Infinity;
  for (const peaks of sides) {
    for (const [mz] of peaks) {
      low = Math.min(low, mz);
      high = Math.max(high, mz);
    }
  }
  if (!Number.isFinite(low)) low = high = 0;
  const span = Math.max(1, high - low);
  const start = low - (span - (high - low)) / 2;
  const svg = ['<path d="M30 158H730" stroke="#97aba7"/>'];
  for (let i = 0; i <= 5; i++) {
    const x = 40 + i * 136;
    svg.push(`<path d="M${x} 32V284" stroke="#d9e3e2"/>
      <text x="${x}" y="319" text-anchor="middle">${(start + span*i/5).toFixed(2)}</text>`);
  }
  sides.forEach((peaks, side) => {
    const max = peaks.reduce((m, p) => Math.max(m, p[1]), 0) || 1;
    const label = side ? "B · Reference" : "A · Query";
    svg.push(`<text x="32" y="${side ? 299 : 22}">${label}</text>`);
    peaks.forEach(([mz, intensity], i) => {
      const x = 40 + 680 * ((mz - start) / span);
      const height = (side ? 120 : -120) * (intensity / max);
      const kind = kinds[side][i];
      svg.push(`<path class="${kind}" stroke="currentColor" stroke-width="3"
        d="M${x} 158v${height}"><title>${kind} · m/z ${mz} · intensity ${intensity}</title></path>`);
    });
  });
  byId("mirror").innerHTML = svg.join("") + '<text x="380" y="343" text-anchor="middle">m/z</text>';
  byId("summary").textContent = `${matched} matched pairs · Precursor Δ (B − A) ${delta.toFixed(4)} Da · Tolerance ±${tolerance} Da`;
  byId("plot").hidden = false;
}

const original = [[82, 18], [105, 40], [120, 100], [150, 62], [191, 25]];
const examples = {
  sample: [314, original.map(([mz, intensity]) => [mz + 14, intensity])],
  identical: [300, original],
  unrelated: [357, [[76, 80], [112, 30], [145, 45], [180, 100], [230, 25]]],
  noisy: [314, [[82, 25], [91, 10], [116, 30], [120.01, 82], [164, 65], [178, 15], [205, 42]]],
};
function mgf(mass, peaks) {
  return ["BEGIN IONS", "PEPMASS=" + mass, ...peaks.map(p => p.join(" ")), "END IONS"].join("\n");
}
for (const [id, [mass, peaks]] of Object.entries(examples)) {
  byId(id).addEventListener("click", () => {
    spectrumA.value = mgf(300, original);
    spectrumB.value = mgf(mass, peaks);
    compare();
  });
}
spectrumA.value = mgf(300, original);
spectrumB.value = mgf(...examples.noisy);
compare();
