"""Read and write RabbitBin membership tables."""

import csv
from pathlib import Path

import numpy as np

MIN_BIN_BP = 200_000


def read_labels(path, names):
    lookup = {name: i for i, name in enumerate(names)}
    labels = np.full(len(names), -1, np.int32)
    mapping = {}
    with Path(path).open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            label = mapping.setdefault(row["BinNum"], len(mapping))
            index = lookup[row["SequenceName"]]
            if labels[index] != -1:
                raise ValueError("duplicate predicted contig")
            labels[index] = label
    return labels


def write_labels(path, names, lengths, labels, min_bp=MIN_BIN_BP):
    good = labels >= 0
    sizes = np.bincount(
        labels[good], weights=lengths[good], minlength=int(labels.max(initial=-1)) + 1
    )
    with Path(path).open("w") as f:
        f.write("BinNum\tSequenceName\n")
        for name, label in zip(names, labels):
            if label >= 0 and sizes[label] >= min_bp:
                f.write(f"{label + 1}\t{name}\n")
