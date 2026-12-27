# MoonSpec validation

## GNPS sample

- Source: [GNPS library MGF export](https://external.gnps2.org/gnpslibrary/ALL_GNPS_NO_PROPOGATED.mgf)
- License: CC0
- Sample: the first 500 spectra in stream order, saved as `validation/data/gnps_500.mgf`
- File SHA-256: `4691cfe9073530cef84b0da064e67ac43f8096842a2c12801130fe8b874b16b6`

## Results

Each raw query is present in the library. This measures self-retrieval, not identification accuracy on independent samples.

MoonSpec v0.7.0 native release run with MoonBit 0.1.20261218. All 500 records parsed and met the search eligibility criteria.

| Metric | Brute force | Indexed |
| --- | ---: | ---: |
| Parsed / attempted | 500 / 500 (100%) | 500 / 500 (100%) |
| Exact-record top-1 | 490 / 500 (98.0%) | 490 / 500 (98.0%) |
| Same-compound name or exact-record top-1 | 492 / 500 (98.4%) | 492 / 500 (98.4%) |
| Mean top-1 cosine | 1.0 | 1.0 |
| Mean time per 500-query pass | 251.18 ms | 262.15 ms |

Index construction took 17.99 ms. The timings are from one local run. `moon test` passed all 36 tests.

## Reproduce

Run from the repository root with the sampled file:

```sh
sha256sum validation/data/gnps_500.mgf
moon run --target native --release validation/runner -- validation/data/gnps_500.mgf
```

To recreate the sample, stream the source and save through the 500th `END IONS` line. The export order can change as the library is updated. To exercise the MSP path, pass `examples/library.msp` to the same runner.

The runner parses each MGF ion block or blank-line-delimited MSP record individually and reports parser errors by record number. Both backends query the same searchable records, which have a positive precursor m/z and at least one positive-intensity peak. Each query can retrieve itself. The core defaults are ±0.5 Da precursor tolerance and ±0.02 Da fragment tolerance. Top-1 accuracy uses all searchable queries, and mean cosine uses returned top hits. Same-compound accuracy counts an exact-record hit or a hit with an identical nonempty GNPS `NAME` field (MSP `Name` for MSP files). This is a name-based proxy for compound identity. Exact-score ties follow each backend's returned order. Search timings average five full query passes after one warm-up pass per backend. Index construction is measured separately.
