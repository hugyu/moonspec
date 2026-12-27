const assert = require("node:assert/strict");
const { readFileSync } = require("node:fs");
const { runInNewContext } = require("node:vm");

const ids = [...readFileSync(__dirname + "/index.html", "utf8").matchAll(/id="([^"]+)"/g)];
const elements = Object.fromEntries(ids.map(([, id]) => [id, {
  value: "",
  addEventListener(type, handler) { this[type] = handler; },
}]));
const context = { document: { getElementById: (id) => elements[id] } };
for (const file of ["moonspec.js", "demo.js"]) {
  runInNewContext(readFileSync(__dirname + "/" + file, "utf8"), context, { filename: file });
}

elements.sample.click();
assert.equal(elements.results.hidden, false);
assert.equal(elements.cosine.textContent, "0.000000");
assert.equal(elements.modifiedCosine.textContent, "1.000000");
assert.equal(elements.spectralEntropy.textContent, "0.000000");

assert.match(elements.summary.textContent, /5 matched pairs.*14.0000.*0.02/);
assert.equal((elements.mirror.innerHTML.match(/class="shifted"/g) || []).length, 10);
elements.identical.click();
assert.match(elements.mirror.innerHTML, /class="direct"/);
elements.unrelated.click();
assert.match(elements.summary.textContent, /^0 matched/);
assert.equal(elements.modifiedCosine.textContent, "0.000000");
elements.noisy.click();
assert.match(elements.summary.textContent, /^4 matched/);
for (const kind of ["direct", "shifted", "unmatched"]) {
  assert.ok(elements.mirror.innerHTML.includes(`class="${kind}"`));
}
assert.match(elements.mirror.innerHTML, /158v-/);
assert.match(elements.mirror.innerHTML, /158v[1-9]/);

function submit(value) {
  elements["spectrum-b"].value = value;
  elements.comparison.submit({ preventDefault() {} });
}

const original = elements["spectrum-a"].value;
submit(original);
for (const key of ["cosine", "modifiedCosine", "spectralEntropy"]) {
  assert.equal(elements[key].textContent, "1.000000");
}
submit("BEGIN IONS\ninvalid peak\nEND IONS");
assert.match(elements.status.textContent, /^Spectrum B: /);
assert.equal(elements.results.hidden, true);
assert.equal(elements.plot.hidden, true);
submit(original + "\n" + original);
assert.match(elements.status.textContent, /exactly one/);
assert.equal(elements.results.hidden, true);
assert.equal(elements.plot.hidden, true);
console.log("Passed browser-script checks for shifted, identical, unrelated, noisy, malformed and multiple spectra.");
