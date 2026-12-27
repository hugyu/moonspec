# MoonSpec validation

The fetch script samples 250 MS2 spectra by default from [MassBank-data](https://github.com/MassBank/MassBank-data). MassBank records carry individual licenses. The script selects records marked CC BY, CC BY-SA, CC BY-NC or another CC BY variant, or CC0. It preserves license strings, attribution fields, original URLs, and SHA-256 hashes in the local source manifest. No MassBank records are included in this repository or the published package.

The script walks the Git tree in deterministic hash order and takes the first eligible records. This is a convenience sample and may be concentrated in a single contributing collection. It limits response bodies read to 19 MB, including GitHub metadata. MassBank native peak lists are converted to MSP with the original m/z, absolute intensities and declared peak counts. The MSP name is the full InChIKey when present, with the first MassBank compound name as a fallback.

## Results

**Real MassBank data was unavailable for this run.** The network request failed in the sandbox, and the execution approval system rejected the retry. There are no real-data metrics or downloaded checksums to report.

The native release runner was verified on the repository's two-record synthetic MSP fixture.

| Metric | Brute force | Indexed |
| --- | ---: | ---: |
| Parsed / attempted | 2 / 2 (100%) | 2 / 2 (100%) |
| Mean top-1 cosine | 1.0 | 1.0 |
| Exact-record top-1 | 100% | 100% |
| Same-compound or exact-record top-1 | 100% | 100% |
| Mean time per two-query pass | 1.78 µs | 1.08 µs |

Index construction took 2.69 µs in this run. The fixture timings only verify that the timing path works.

## Reproduce

From the repository root, run:

```sh
python3 validation/fetch_massbank.py
(cd validation/data && sha256sum -c SHA256SUMS)
~/.moon/bin/moon run --target native --release validation/runner -- validation/data/massbank.msp
```

Record the commit from `validation/data/sources.json` alongside measured results and pass it to `fetch_massbank.py --ref <commit>` to reproduce the same sample. To reproduce the local smoke check, pass `examples/library.msp` to the runner.

The runner parses blank-line-delimited MSP records individually and reports the searchable count after requiring a positive precursor m/z and at least one positive-intensity peak. It uses the same searchable library for both backends and queries each spectrum against that library, including itself. Both methods use the core defaults (±0.5 Da precursor and ±0.02 Da fragment tolerance). The mean cosine covers returned hits. Accuracy uses all searchable queries, and compound agreement uses the identity stored in the MSP name. Exact-score ties follow each backend's returned order. Timings include five full search passes after one warm-up per backend and report the index build separately. Self-retrieval measures round-trip retrieval on this sample.
