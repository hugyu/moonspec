#!/usr/bin/env python3
"""Fetch a bounded, deterministic sample of public MassBank MS2 records."""
import argparse
import hashlib
import json
from pathlib import Path
import re
from urllib.error import HTTPError
from urllib.parse import quote
from urllib.request import urlopen

REPO = "https://github.com/MassBank/MassBank-data"
CONTRIBUTORS = ("BML", "Eawag", "RIKEN", "UFZ")
RAW = "https://raw.githubusercontent.com/MassBank/MassBank-data"
LIMIT = 19_000_000


def to_msp(record):
    fields = dict(line.split(": ", 1) for line in record.splitlines() if ": " in line)
    precursor = re.search(r"^MS\$FOCUSED_ION: PRECURSOR_M/Z (\S+)", record, re.M)
    if not (
        re.search(r"^AC\$MASS_SPECTROMETRY: MS_TYPE MS2\s*$", record, re.M)
        and re.fullmatch(r"(?:CC BY|CC0)(?: [0-9.]+)?", fields.get("LICENSE", "").strip())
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
    parser.add_argument("--ref", default="main", help="GitHub ref or pinned commit SHA")
    parser.add_argument("--count", type=int, choices=range(200, 501), default=250,
                        metavar="200..500")
    parser.add_argument("--paths", type=Path,
                        help="local list of CONTRIBUTOR/ACCESSION.txt paths, one per line")
    args = parser.parse_args()
    ref = quote(args.ref, safe="")
    remaining = LIMIT

    def fetch(url):
        nonlocal remaining
        if remaining == 0:
            raise RuntimeError("download budget exhausted")
        try:
            with urlopen(url, timeout=30) as response:
                body = response.read(remaining)
        except OSError as error:
            if isinstance(error, HTTPError) and error.code == 404:
                raise
            raise RuntimeError(f"{url}: {error}") from error
        remaining -= len(body)
        if remaining == 0:
            raise RuntimeError("download budget exhausted")
        return body

    def sample_key(value):
        return hashlib.sha256(value.encode()).digest()

    if args.paths:
        paths = args.paths.read_text().splitlines()
    else:
        paths = []
        missing = []
        for contributor in CONTRIBUTORS:
            url = f"{REPO}/tree/{ref}/{contributor}"
            try:
                page = fetch(url).decode("utf-8")
            except HTTPError as error:
                error.close()
                if error.code != 404:
                    raise
                missing.append(contributor)
                continue
            # GitHub embeds the visible directory entries in its HTML payload.
            paths.extend(re.findall(rf'{contributor}/[A-Za-z0-9_.-]+\.txt', page))
        if missing:
            print(f"Contributor pages returned HTTP 404: {', '.join(missing)}")
        if not paths:
            raise RuntimeError("GitHub directory pages yielded no record paths; supply --paths")

    paths = sorted({path.strip() for path in paths if path.strip()}, key=sample_key)
    if any(not re.fullmatch(r"[A-Za-z0-9_-]+/[A-Za-z0-9_-]+\.txt", path)
           for path in paths):
        raise RuntimeError("expected CONTRIBUTOR/ACCESSION.txt record paths")
    spectra = []
    sources = []
    accessions = set()
    for path in paths:
        url = f"{RAW}/{ref}/{quote(path)}"
        try:
            body = fetch(url)
        except HTTPError as error:
            error.close()
            if error.code != 404:
                raise
            print(f"Record returned HTTP 404: {path}")
            continue
        # UTF-8 BOMs and CRLF are normalized only for conversion.
        item = to_msp(body.decode("utf-8-sig"))
        if item is None:
            continue
        msp, credit = item
        if credit["ACCESSION"] in accessions:
            continue
        accessions.add(credit["ACCESSION"])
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
        "ref": args.ref,
        "downloaded_body_bytes": LIMIT - remaining,
        "records": sources,
    }, indent=2) + "\n").encode()
    files = {"massbank.msp": sample, "sources.json": manifest}
    for name, body in files.items():
        (output / name).write_bytes(body)
    (output / "SHA256SUMS").write_text("".join(
        f"{hashlib.sha256(body).hexdigest()}  {name}\n" for name, body in files.items()
    ))
    print(f"Wrote {len(spectra)} spectra from {args.ref} ({LIMIT - remaining} downloaded bytes)")


if __name__ == "__main__":
    try:
        main()
    except (OSError, RuntimeError) as error:
        raise SystemExit(f"MassBank fetch failed: {error}") from error
