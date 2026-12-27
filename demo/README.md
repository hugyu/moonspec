# Browser demo

From the repository root, compile the MoonSpec scoring code to JavaScript and copy the generated bundle next to the page.

```sh
~/.moon/bin/moon build --target js --release demo/app
cp _build/js/release/build/demo/app/app.js demo/moonspec.js
```

Open `demo/index.html` directly in a browser. The three local files `index.html`, `demo.js`, and `moonspec.js` are all the page needs. Paste one MGF spectrum per field or choose Identical, Structural analog, Unrelated, or Noisy. The SVG shows the query above and reference below, each scaled to its own tallest peak. Hover over a peak for m/z, intensity and modified cosine match type. All three scores use MoonSpec's default fragment tolerance and the parsed peaks directly.

Run `node demo/check.cjs` after building. The Node check loads the compiled MoonBit bundle and the page script with a minimal DOM stub. It exercises the sample and submit buttons, direct and precursor-shifted matches, malformed MGF, and multiple spectra in one field. This checks the scripts without rendering the page.
