"""Fetch and verify the two public MetaCAT inputs used by the marker ensemble."""

import argparse
import ast
import gzip
import hashlib
import urllib.request
from pathlib import Path

METACAT = Path(__file__).resolve().parents[2] / "data/marker"
SOURCE = "https://raw.githubusercontent.com/liu-congcong/MetaCAT/5de573fbce0a6549010b07002e278620a7da22b9/MetaCAT/"
DIGESTS = {
    "marker.py": "93fc55aadf03cbd518c096846dfabd0d21b5a8dc75a04d2c98b01753cef86404",
    "markers.gz": "46169ef476d73e6b362bbe844acd9c33577c4f36c9129845903461acc0d5bcc8",
}


def check_reference(fetch=False):
    for filename, digest in DIGESTS.items():
        path = METACAT / filename
        if fetch and not path.is_file():
            METACAT.mkdir(parents=True, exist_ok=True)
            with urllib.request.urlopen(SOURCE + filename, timeout=60) as response:
                data = response.read()
            if hashlib.sha256(data).hexdigest() != digest:
                raise ValueError(f"unexpected checksum for {filename}")
            path.write_bytes(data)
        if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"missing or incorrect marker reference {path} (run build.sh)")


def profile_database():
    # The caller loads the private backend first. Read just the dictionary
    # literal from the upstream mapping without executing downloaded code.
    import pyhmmer

    check_reference()
    tree = ast.parse((METACAT / "marker.py").read_text())
    mapping = next(
        ast.literal_eval(node.value)
        for node in tree.body
        if isinstance(node, ast.Assign)
        and isinstance(node.targets[0], ast.Name)
        and node.targets[0].id == "markerHash"
    )
    with gzip.open(METACAT / "markers.gz", "rb") as stream:
        with pyhmmer.plan7.HMMFile(stream) as source:
            hmms = list(source)
    thresholds = {}
    for hmm in hmms:
        accession = hmm.accession
        cutoffs = hmm.cutoffs.trusted if accession.startswith("TIGR") else hmm.cutoffs.gathering
        if cutoffs is None:
            raise ValueError("missing curated cutoff for " + accession)
        thresholds[accession] = cutoffs[0]
    if thresholds.keys() != mapping.keys() or set(mapping.values()) != set(range(120)):
        raise ValueError("marker profiles and mapping disagree")
    return hmms, thresholds, mapping


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true", help="download missing reference files")
    check_reference(fetch=parser.parse_args().fetch)
