# MoonSpec validation

The fetch script samples 250 MS2 spectra by default from [MassBank-data](https://github.com/MassBank/MassBank-data). MassBank records carry individual licenses. The script selects records marked CC BY, CC BY-SA, CC BY-NC or another CC BY variant, or CC0. It preserves license strings, attribution fields, original URLs, and SHA-256 hashes in the local source manifest. No MassBank records are included in this repository or the published package.

The script walks the Git tree in deterministic hash order and takes the first eligible records. This is a convenience sample and may be concentrated in a single contributing collection. It limits response bodies read to 19 MB, including GitHub metadata. MassBank native peak lists are converted to MSP with the original m/z, absolute intensities and declared peak counts. The MSP name is the full InChIKey when present, with the first MassBank compound name as a fallback.

## Results

**Real-data validation remains blocked for v0.6.0.** The initial GitHub API attempt was reported as HTTP 403 (rate limit). Every direct request below failed inside the sandbox with curl exit 7 while connecting to `hatch-egress-proxy:3128`, before receiving an HTTP response or any body bytes. The execution approval system rejected the escalated retries for the raw MassBank record, MassBank EU, GNPS download, MassIVE portal, and MoNA listing with `Rejected("approval request failed")`.

| Route | Endpoint attempted |
| --- | --- |
| Raw GitHub, MassBank | `https://raw.githubusercontent.com/MassBank/MassBank-data/main/RIKEN/PR100001.txt` and `https://raw.githubusercontent.com/MassBank/MassBank-data/main/RIKEN/MSBNK-RIKEN-PR100001.txt` |
| Raw GitHub, matchms fixture | `https://raw.githubusercontent.com/matchms/matchms/main/tests/testdata/gnps.mgf` |
| MassBank EU | `https://massbank.eu/MassBank/RecordDisplay?id=MSBNK-RIKEN-PR100001` |
| GNPS | `https://gnps.ucsd.edu/ProteoSAFe/DownloadResultFile?forceDownload=true` (HEAD), then `https://gnps.ucsd.edu/ProteoSAFe/DownloadResultFile?file=f.GNPS%2Flibraries%2FALL_GNPS.mgf&forceDownload=true` |
| MassIVE | `https://massive.ucsd.edu/ProteoSAFe/static/massive.jsp` |
| MoNA | `https://mona.fiehnlab.ucdavis.edu/rest/downloads/list?category=all` and `https://mona.fiehnlab.ucdavis.edu/rest/downloads/retrieve/2c8b7920-f664-4e2a-9ee8-4c3fc8e952e1` |

The requested sample yielded zero downloaded spectra and zero response body bytes. Real-data metrics, verified record licenses, and source checksums are unavailable.

### Synthetic smoke check

The native release runner processed the repository's two-record MIT-licensed `examples/library.msp` fixture using MoonBit 0.1.20261218. Fixture SHA-256 is `1a1ba9ee88e330d4f2c66b65466627c538deb0457f6bcb173d664fcb4cf1b26b`.

| Metric | Brute force | Indexed |
| --- | ---: | ---: |
| Parsed / attempted | 2 / 2 (100%) | 2 / 2 (100%) |
| Mean top-1 cosine | 1.0 | 1.0 |
| Exact-record top-1 | 100% | 100% |
| Same-compound or exact-record top-1 | 100% | 100% |
| Mean time per two-query pass | 1.83 µs | 1.09 µs |

Index construction took 3.24 µs. These timings are for the synthetic fixture.

## Reproduce

From the repository root, run:

```sh
python3 validation/fetch_massbank.py
(cd validation/data && sha256sum -c SHA256SUMS)
~/.moon/bin/moon run --target native --release validation/runner -- validation/data/massbank.msp
```

Record the commit from `validation/data/sources.json` alongside measured results and pass it to `fetch_massbank.py --ref <commit>` to reproduce the same sample. To reproduce the local smoke check, pass `examples/library.msp` to the runner.

The runner parses blank-line-delimited MSP records individually and reports the searchable count after requiring a positive precursor m/z and at least one positive-intensity peak. It uses the same searchable library for both backends and queries each spectrum against that library, including itself. Both methods use the core defaults (±0.5 Da precursor and ±0.02 Da fragment tolerance). The mean cosine covers returned hits. Accuracy uses all searchable queries, and compound agreement uses the identity stored in the MSP name. Exact-score ties follow each backend's returned order. Timings include five full search passes after one warm-up per backend and report the index build separately. Self-retrieval measures round-trip retrieval on this sample.
