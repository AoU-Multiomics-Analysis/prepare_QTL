"""Read mitochondrial CpG calls and preserve their BED spans in exports."""

from bisect import bisect_left
from collections import defaultdict
import gzip


LEGACY_CALL_FIELDS = (
    "donor_id", "run_id", "target_depth", "seed", "chrom", "begin", "end", "coverage", "mod_score",
)
CALL_FIELDS = LEGACY_CALL_FIELDS + ("discretized_mod_score",)
MITOCHONDRIAL_CONTIGS = ("chrM", "MT", "M", "chrMT", "NC_012920", "NC_012920.1")
BED_COLUMNS = {"chrom", "begin", "end", "mod_score", "type", "cov"}
CALLER_KEYS = ("pb-cpg-tools-version", "pileup-mode", "modsites-mode", "min-coverage", "min-mapq")


def open_text(path):
    with path.open("rb") as source:
        compressed = source.read(2) == b"\x1f\x8b"
    opener = gzip.open if compressed else open
    return opener(path, "rt", encoding="utf-8", newline="")


def integer(value, minimum, where):
    try:
        number = int(value)
    except ValueError as error:
        raise ValueError(f"{where} must be an integer") from error
    if number < minimum:
        raise ValueError(f"{where} must be at least {minimum}")
    return number


def modification_score(value, field, where):
    try:
        score = float(value)
    except ValueError as error:
        raise ValueError(f"{where} requires a numeric {field}") from error
    if not 0 <= score <= 100:
        raise ValueError(f"{where} {field} must be between 0 and 100")
    return score


def read_mask(path, contig, length, reference):
    intervals = []
    aliases = set(MITOCHONDRIAL_CONTIGS) - {contig}
    with open_text(path) as source:
        for line_number, line in enumerate(source, start=1):
            if (
                reference is not None and line.startswith("##reference=")
                and line.rstrip().split("=", 1)[1] != reference
            ):
                raise ValueError("NUMT mask reference metadata disagrees with --mask-reference")
            if not line.strip() or line.startswith(("#", "track ", "browser ")):
                continue
            fields = line.rstrip("\r\n").split("\t")
            where = f"NUMT mask line {line_number}"
            if fields[0] in aliases:
                raise ValueError(
                    f"{where} uses a mitochondrial alias. Expected {contig}"
                )
            if fields[0] != contig:
                continue
            if len(fields) < 3:
                raise ValueError(f"{where} needs chromosome, start, and end")
            start = integer(fields[1], 0, f"{where} start")
            end = integer(fields[2], start + 1, f"{where} end")
            if end > length:
                raise ValueError(f"{where} extends beyond the declared contig length")
            intervals.append((start, end))
    if not intervals:
        raise ValueError(f"NUMT mask has no intervals for {contig}")
    starts = []
    ends = []
    for start, end in sorted(intervals):
        if ends and start <= ends[-1]:
            ends[-1] = max(ends[-1], end)
        else:
            starts.append(start)
            ends.append(end)
    return starts, ends


def read_bed(path, contig, mask, length, reference, *, allow_multiple_sources=False):
    metadata = None
    caller = defaultdict(set)
    seen = set()
    panel = {}
    with open_text(path) as source:
        for line_number, line in enumerate(source, start=1):
            if line.startswith("##"):
                key, _, value = line[2:].rstrip().partition("=")
                if key in CALLER_KEYS or key in {"basemod-source", "reference"}:
                    caller[key].add(value)
                continue
            if not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            where = f"BED {path}, line {line_number}"
            if metadata is None:
                fields[0] = fields[0].removeprefix("#")
                if not BED_COLUMNS.issubset(fields) or len(set(fields)) != len(fields):
                    raise ValueError(f"{where} requires the pb-CpG-tools column header")
                metadata = dict(zip(fields, range(len(fields))))
                continue
            if line.startswith("#"):
                continue
            if len(fields) != len(metadata):
                raise ValueError(f"{where} has the wrong number of fields")
            if fields[metadata["chrom"]] != contig:
                raise ValueError(f"{where} has an unexpected contig. Expected only {contig}")
            begin = integer(fields[metadata["begin"]], 0, f"{where} begin")
            if integer(fields[metadata["end"]], begin + 1, f"{where} end") != begin + 1 or begin + 2 > length:
                raise ValueError(f"{where} must be a one-base CpG call with a dyad within the contig")
            coverage = integer(fields[metadata["cov"]], 0, f"{where} coverage")
            if fields[metadata["type"]].casefold() not in {"total", "combined"}:
                raise ValueError(f"{where} requires a combined CpG call")
            score = modification_score(fields[metadata["mod_score"]], "modification score", where)
            discretized_score = None
            if "discretized_mod_score" in metadata:
                discretized_score = fields[metadata["discretized_mod_score"]]
                modification_score(discretized_score, "discretized_mod_score", where)
            if begin in seen:
                raise ValueError(f"{where} has a duplicate CpG position")
            seen.add(begin)
            if not masked_cpg(begin, mask):
                panel[begin] = (coverage, score, discretized_score)
    if metadata is None:
        raise ValueError(f"BED {path} does not have the pb-CpG-tools column header")
    for key in CALLER_KEYS:
        if len(caller[key]) != 1 or "" in caller[key]:
            raise ValueError(f"BED {path} requires exactly one nonempty {key} header value")
    sources = caller["basemod-source"]
    if caller["pileup-mode"] != {"model"} or (len(sources) > 1 and not allow_multiple_sources):
        raise ValueError(f"BED {path} must use model mode and at most one base-modification caller")
    if reference is not None and caller["reference"] and caller["reference"] != {reference}:
        raise ValueError(f"BED {path} reference metadata disagrees with --bed-reference")
    profile = {key: next(iter(caller[key])) for key in CALLER_KEYS}
    profile["basemod-source"] = "; ".join(sorted(sources)) if sources else "unrecorded"
    min_coverage = integer(profile["min-coverage"], 1, f"BED {path} minimum coverage")
    if any(coverage < min_coverage for coverage, _, _ in panel.values()):
        raise ValueError(f"BED {path} has calls below its declared minimum coverage")
    return panel, profile, len(seen)


def masked_cpg(begin, mask):
    # The dyad spans two bases even though the source BED span is one base.
    starts, ends = mask
    index = bisect_left(starts, begin + 2) - 1
    return index >= 0 and ends[index] > begin
