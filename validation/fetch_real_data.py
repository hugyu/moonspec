#!/usr/bin/env python3
"""Download a bounded sample from the public GNPS small-molecule MS/MS library."""
import argparse
import hashlib
import json
import math
from pathlib import Path
from urllib.request import urlopen

SOURCE = (
    "https://gnps.ucsd.edu/ProteoSAFe/DownloadLibrary"
    "?library=GNPS-COLLECTIONS-SMALLMOLECULES&format=mgf"
)
LICENSE = "CC0-1.0"
LICENSE_SOURCE = "https://ccms-ucsd.github.io/GNPSDocumentation/gnpslibraries/"
LIMIT = 19_000_000


def to_msp(lines):
    fields = {}
    peaks = []
    positive_intensity = False
    for line in lines[1:-1]:
        line = line.decode("utf-8", errors="replace").strip()
        if not line or line.startswith(("#", ";", "!", "/")):
            continue
        key, separator, value = line.partition("=")
        if separator:
            fields[key.upper()] = value.strip()
            continue
        values = line.split()
        if len(values) < 2:
            return None
        mz, intensity = values[:2]
        try:
            mass, abundance = float(mz), float(intensity)
        except ValueError:
            return None
        if not (math.isfinite(mass) and mass > 0 and math.isfinite(abundance) and abundance >= 0):
            return None
        positive_intensity |= abundance > 0
        peaks.append(f"{mz} {intensity}")

    precursor = fields.get("PEPMASS", "").split()
    if not precursor or not positive_intensity:
        return None
    try:
        mass = float(precursor[0])
    except ValueError:
        return None
    if not math.isfinite(mass) or mass <= 0:
        return None

    accession = fields.get("SPECTRUMID") or fields.get("SCANS") or fields.get("TITLE")
    if not accession:
        return None
    identity = fields.get("INCHIKEY") or fields.get("NAME") or fields.get("TITLE") or accession
    record = "\n".join([
        f"Name: {identity}",
        f"Comment: GNPS spectrum {accession}",
        f"PrecursorMZ: {precursor[0]}",
        f"Num Peaks: {len(peaks)}",
        *peaks,
    ])
    return record, {"id": accession, "mgf_block_sha256": digest(b"".join(lines))}


def digest(body):
    return hashlib.sha256(body).hexdigest()


def fetch(count):
    spectra = []
    records = []
    seen = set()
    downloaded = 0
    block = []
    with urlopen(SOURCE, timeout=60) as response:
        resolved_url = response.geturl()
        while downloaded < LIMIT:
            line = response.readline(LIMIT - downloaded)
            if not line:
                break
            downloaded += len(line)
            marker = line.strip()
            if marker == b"BEGIN IONS":
                block = [line]
            elif block:
                block.append(line)
                if marker != b"END IONS":
                    continue
                result = to_msp(block)
                block = []
                if result is None:
                    continue
                record, provenance = result
                if provenance["id"] in seen:
                    continue
                seen.add(provenance["id"])
                spectra.append(record)
                records.append(provenance)
                if len(spectra) == count:
                    return spectra, records, downloaded, resolved_url
    raise RuntimeError(
        f"{SOURCE}: found {len(spectra)} of {count} requested spectra after reading "
        f"{downloaded} bytes (limit {LIMIT})"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--count", type=int, choices=range(200, 501), default=250,
                        metavar="200..500")
    args = parser.parse_args()
    spectra, records, downloaded, resolved_url = fetch(args.count)
    sample = ("\n\n".join(spectra) + "\n").encode("utf-8")
    manifest = (json.dumps({
        "source": "GNPS-COLLECTIONS-SMALLMOLECULES",
        "url": SOURCE,
        "resolved_url": resolved_url,
        "license": LICENSE,
        "license_source": LICENSE_SOURCE,
        "selection": "First distinct eligible spectra in MGF export order",
        "response_body_bytes_read": downloaded,
        "sample": {"file": "gnps.msp", "count": len(records), "sha256": digest(sample)},
        "records": records,
    }, indent=2) + "\n").encode("utf-8")

    output = Path(__file__).resolve().parent / "data"
    output.mkdir(exist_ok=True)
    files = {"gnps.msp": sample, "gnps-sources.json": manifest}
    for name, body in files.items():
        (output / name).write_bytes(body)
    (output / "GNPS-SHA256SUMS").write_text("".join(
        f"{digest(body)}  {name}\n" for name, body in files.items()
    ), encoding="utf-8")
    print(f"Wrote {len(spectra)} GNPS spectra after reading {downloaded} bytes")


if __name__ == "__main__":
    try:
        main()
    except (OSError, RuntimeError) as error:
        raise SystemExit(f"GNPS fetch failed: {error}") from error
