#!/usr/bin/env python3
"""Sync the chromosome task's generated copy of the MethBat merge worker."""

import argparse
from pathlib import Path
import re


DELIMITER = b"METHBAT_CHROMOSOME_MERGE_PY"
OPENING = b"<<'" + DELIMITER + b"'"
CLOSING = re.compile(rb"^" + DELIMITER + rb"\r?$", re.MULTILINE)


def worker_bounds(path, contents):
    closing = list(CLOSING.finditer(contents))
    if contents.count(OPENING) != 1 or len(closing) != 1:
        raise ValueError(f"{path}: expected one opening and one closing merge worker marker")
    opening = contents.index(OPENING)
    newline = contents.find(b"\n", opening + len(OPENING))
    if newline == -1 or newline >= closing[0].start():
        raise ValueError(f"{path}: merge worker markers must be on separate lines in order")
    return newline + 1, closing[0].start()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Fail if the generated copy differs")
    args = parser.parse_args()

    directory = Path(__file__).resolve().parents[2] / "workflows" / "methylation"
    source = directory / "MethBat_jointseg_merge_files.wdl"
    target = directory / "MethBat_jointseg_bychromosome.wdl"
    try:
        canonical = source.read_bytes()
        generated = target.read_bytes()
        source_start, source_end = worker_bounds(source, canonical)
        target_start, target_end = worker_bounds(target, generated)
        worker = canonical[source_start:source_end]
        if generated[target_start:target_end] == worker:
            return
        if args.check:
            parser.exit(1, f"{target}: stale merge worker. Run python3 tools/methbat/sync_merge_worker.py\n")
        target.write_bytes(generated[:target_start] + worker + generated[target_end:])
    except (OSError, ValueError) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
