# MoonSpec validation

## GNPS sample

- Source: [GNPS library MGF export](https://external.gnps2.org/gnpslibrary/ALL_GNPS_NO_PROPOGATED.mgf)
- License: CC0
- Sample: the first 500 spectra in stream order, saved as `validation/data/gnps_500.mgf`
- File SHA-256: `4691cfe9073530cef84b0da064e67ac43f8096842a2c12801130fe8b874b16b6`

## Results for v0.8.0

All 500 GNPS records parsed and were searchable. With unmodified queries in the library, both backends returned 500 hits with mean top-1 cosine 1.0. Both reproduced the v0.7.0 exact-record and same-name rates.

| Top-1 measure | Clean | Perturbed | Change (percentage points) |
| --- | ---: | ---: | ---: |
| Exact record in full library | 490/500 (98.0%) | 444/500 (88.8%) | −9.2 |
| Exact record or same name | 492/500 (98.4%) | 482/500 (96.4%) | −2.0 |
| Same name after excluding self | 117/500 (23.4%) | 119/500 (23.8%) | +0.4 |
| Excluding self, repeated names only | 117/203 (57.6%) | 119/203 (58.6%) | +1.0 |

The experiments use brute-force cosine on raw peaks. We request two hits and take the first whose library index differs from the query. This gives the top remaining hit after excluding exactly one record. Ties favor lower library indices. Zero-score candidates are retained. In each condition 284 queries had a non-self candidate within the precursor window. Missing hits count as misses. Only 203 queries had another identical nonempty name anywhere in the library.

For each query the runner seeds a 32-bit linear congruential generator with its one-based searchable record number. It drops each peak with probability 0.30, multiplies retained intensities by uniform factors in [0.5, 1.5), and adds ceil(original peak count / 5) noise peaks with uniform m/z from zero to the precursor and intensities up to 20% of the original base peak. The library and precursors remain unchanged.

The leave-one-out result increased by two hits in this single deterministic perturbation. This does not establish a robustness gain. Exact names can include adduct labels, and replicate records can be highly similar. These rates cannot establish accuracy on independent unknown samples.

## Local timings

MoonBit 0.1.20261218, native release. Each query time covers 500 clean queries with self included, averaged over five passes after warm-up. Two v0.8.0 runs illustrate timing variability.

| Operation | v0.7.0 | v0.8.0 run 1 | v0.8.0 run 2 |
| --- | ---: | ---: | ---: |
| Brute force | 228.48 ms | 63.99 ms | 81.95 ms |
| Indexed | 273.15 ms | 92.65 ms | 124.44 ms |
| Index construction | 19.74 ms | 21.07 ms | 28.57 ms |

Both searches improved. Index construction took longer with cached reference data, and indexed queries remained slower than brute force on this sample.

## Reproduce

Run from the repository root with the sampled file:

```sh
sha256sum validation/data/gnps_500.mgf
moon run --target native --release validation/runner -- validation/data/gnps_500.mgf
```

To recreate the sample, stream the source and save through the 500th `END IONS` line. The export order can change as the library is updated. To exercise the MSP path, pass `examples/library.msp` to the same runner.

The runner parses each MGF ion block or blank-line-delimited MSP record individually and reports parser errors by record number. Both backends query the same searchable records, which have a positive precursor m/z and at least one positive-intensity peak. The core defaults are ±0.5 Da precursor tolerance and ±0.02 Da fragment tolerance. Top-1 accuracy uses all searchable queries, and mean cosine uses returned top hits. Same-compound accuracy counts an exact-record hit or a hit with an identical nonempty GNPS `NAME` field (MSP `Name` for MSP files). This is a name-based proxy for compound identity. Search timings average five full query passes after one warm-up pass per backend. Index construction is measured separately.
