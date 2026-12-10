#!/usr/bin/env python3
"""Sync the copy of the MethBat variability filter embedded in the WDL."""

import argparse
from pathlib import Path


DELIMITER = b"METHBAT_SIGNED_VARIABILITY_R"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Fail if the embedded filter differs")
    args = parser.parse_args()

    source = Path(__file__).with_name("methbat_filter_variability.R")
    target = source.resolve().parents[2] / "workflows/methylation/MethBat_aggregate_profiles.wdl"
    opening = b"<<'" + DELIMITER + b"'\n"
    closing = b"\n" + DELIMITER + b"\n"

    try:
        current = target.read_bytes()
        script = source.read_bytes().rstrip(b"\n")
        if current.count(opening) != 1 or current.count(closing) != 1:
            raise ValueError(f"{target}: expected one pair of variability filter markers")
        before, _, embedded = current.partition(opening)
        _, marker, after = embedded.partition(closing)
        if not marker or DELIMITER in script:
            raise ValueError(f"{target}: invalid variability filter markers")
        updated = before + opening + script + closing + after
        if current == updated:
            return
        if args.check:
            parser.exit(1, f"{target}: run python3 tools/methbat/sync_variability_filter.py\n")
        target.write_bytes(updated)
    except (OSError, ValueError) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
