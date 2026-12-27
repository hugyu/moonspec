#!/usr/bin/env python3
"""Fetch a bounded, deterministic sample of public MassBank MS2 records."""
import argparse
import hashlib
import json
from pathlib import Path
import re
from urllib.parse import quote
from urllib.request import urlopen

API = "https://api.github.com/repos/MassBank/MassBank-data"
RAW = "https://raw.githubusercontent.com/MassBank/MassBank-data"
LIMIT = 19_000_000


def to_msp(record):
    fields = dict(line.split(": ", 1) for line in record.splitlines() if ": " in line)
    precursor = re.search(r"^MS\$FOCUSED_ION: PRECURSOR_M/Z (\S+)", record, re.M)
    if not (
        re.search(r"^AC\$MASS_SPECTROMETRY: MS_TYPE MS2\s*$", record, re.M)
        and fields.get("LICENSE", "").startswith(("CC BY", "CC0"))
        and precursor
        and fields.get("CH$NAME")
        and fields.get("ACCESSION")
        and fields.get("PK$NUM_PEAK") is not None
    ):
        return None
    # The last token of each native peak row is MassBank's relative intensity.
    _, marker, tail = record.partition("PK$PEAK:")
    if not marker:
        return None
    rows = []
    for line in tail.splitlines()[1:]:
        if line.strip() == "//":
            break
        mz, intensity, _ = line.split()
        rows.append(f"{mz} {intensity}")
    # MassBank permits multiple names. Use the first as a fallback identity.
    name = re.search(r"^CH\$NAME: (.+)", record, re.M)[1]
    inchikey = re.search(r"^CH\$LINK: INCHIKEY (\S+)", record, re.M)
    identity = inchikey[1] if inchikey else name
    return "\n".join([
        f"Name: {identity}",
        f"Comment: MassBank accession {fields['ACCESSION']}",
        f"PrecursorMZ: {precursor[1]}",
        f"Num Peaks: {fields['PK$NUM_PEAK']}",
        *rows,
    ]), {key: fields.get(key) for key in ("ACCESSION", "LICENSE", "AUTHORS", "COPYRIGHT")}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ref", default="HEAD", help="GitHub ref or pinned commit SHA")
    parser.add_argument("--count", type=int, choices=range(200, 501), default=250,
                        metavar="200..500")
    args = parser.parse_args()
    remaining = LIMIT

    def fetch(url):
        nonlocal remaining
        if remaining == 0:
            raise RuntimeError("download budget exhausted")
        with urlopen(url, timeout=30) as response:
            body = response.read(remaining)
        remaining -= len(body)
        if remaining == 0:
            raise RuntimeError("download budget exhausted")
        return body

    revision = json.loads(fetch(f"{API}/commits/{quote(args.ref, safe='')}"))
    commit = revision["sha"]

    def sample_key(value):
        return hashlib.sha256(value.encode()).digest()

    def candidate_paths(tree_sha, prefix=""):
        entries = json.loads(fetch(f"{API}/git/trees/{tree_sha}"))["tree"]
        for entry in sorted(entries, key=lambda entry: sample_key(prefix + entry["path"])):
            path = prefix + entry["path"]
            if entry["type"] == "tree" and not entry["path"].startswith("."):
                yield from candidate_paths(entry["sha"], path + "/")
            elif (prefix and entry["type"] == "blob" and path.endswith(".txt")
                  and entry.get("size", 0) <= 32_000):
                yield path

    paths = candidate_paths(revision["commit"]["tree"]["sha"])
    spectra = []
    sources = []
    for path in paths:
        url = f"{RAW}/{commit}/{quote(path)}"
        body = fetch(url)
        # UTF-8 BOMs and CRLF are normalized only for conversion.
        item = to_msp(body.decode("utf-8-sig"))
        if item is None:
            continue
        msp, credit = item
        spectra.append(msp)
        sources.append({**credit, "url": url, "sha256": hashlib.sha256(body).hexdigest()})
        if len(spectra) == args.count:
            break
    if len(spectra) != args.count:
        raise RuntimeError(f"found only {len(spectra)} eligible MS2 records")
    output = Path(__file__).resolve().parent / "data"
    output.mkdir(exist_ok=True)
    sample = ("\n\n".join(spectra) + "\n").encode()
    manifest = (json.dumps({
        "commit": commit,
        "downloaded_body_bytes": LIMIT - remaining,
        "records": sources,
    }, indent=2) + "\n").encode()
    files = {"massbank.msp": sample, "sources.json": manifest}
    for name, body in files.items():
        (output / name).write_bytes(body)
    (output / "SHA256SUMS").write_text("".join(
        f"{hashlib.sha256(body).hexdigest()}  {name}\n" for name, body in files.items()
    ))
    print(f"Wrote {len(spectra)} spectra from {commit} ({LIMIT - remaining} downloaded bytes)")


if __name__ == "__main__":
    try:
        main()
    except (OSError, RuntimeError) as error:
        raise SystemExit(f"MassBank fetch failed: {error}") from error
