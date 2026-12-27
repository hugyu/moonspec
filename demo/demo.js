"use strict";

const byId = (id) => document.getElementById(id);
const spectrumA = byId("spectrum-a");
const spectrumB = byId("spectrum-b");
const statusMessage = byId("status");
const results = byId("results");

function compare() {
  results.hidden = true;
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
  results.hidden = false;
}

byId("comparison").addEventListener("submit", (event) => {
  event.preventDefault();
  compare();
});

byId("sample").addEventListener("click", () => {
  spectrumA.value = [
    "BEGIN IONS", "TITLE=Sample A", "PEPMASS=300", "120 10", "150 20", "END IONS",
  ].join("\n");
  spectrumB.value = [
    "BEGIN IONS", "TITLE=Sample B", "PEPMASS=314", "134 10", "164 20", "END IONS",
  ].join("\n");
  compare();
});

if (typeof globalThis.moonspecCompare !== "function") compare();
