"""Scan the cohort once and keep each participant's heterozygous SNPs."""

import argparse
from pathlib import Path
import subprocess

import pysam

from local_inputs import check_sample, local_file


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", required=True)
    parser.add_argument("--index", required=True)
    parser.add_argument("--samples-file", required=True)
    parser.add_argument("--sample-count", required=True, type=int)
    parser.add_argument("--pass-only", required=True, choices=("0", "1"))
    args = parser.parse_args()

    vcf = local_file(args.vcf, "cohort VCF")
    index = local_file(args.index, "cohort index")
    names = local_file(args.samples_file, "sample list")
    samples = names.read_text().splitlines()
    if not samples or len(samples) != args.sample_count:
        parser.error("Expected one nonempty sample ID per input BAM.")
    for sample in samples:
        check_sample(sample)
    if len(set(samples)) != len(samples):
        parser.error("Duplicate VCF sample ID. Use one BAM per participant.")

    with pysam.VariantFile(str(vcf), index_filename=str(index)) as cohort:
        if cohort.index is None or not cohort.index.keys():
            parser.error("Invalid cohort index. Supply the matching TBI or CSI.")
        if "GT" not in cohort.header.formats:
            parser.error("The VCF header does not define FORMAT/GT.")
        for i, sample in enumerate(samples):
            if sample not in cohort.header.samples:
                parser.error(f"The VCF has no matching sample for input {i + 1}.")

    # Use stable numeric names. Match the lexical order of both WDL globs.
    with open("split.tsv", "w") as mapping:
        for i, sample in enumerate(samples):
            print(sample, "-", f"{i:06d}", sep="\t", file=mapping)

    # Subset first. The split plugin tests GT on each single-sample output.
    view = [
        "bcftools",
        "view",
        "--no-version",
        "-Ou",
        "-I",
        "-S",
        str(names),
        "-m2",
        "-M2",
        "-v",
        "snps",
    ]
    if args.pass_only == "1":
        view.extend(["-f", "PASS"])
    split = [
        "bcftools",
        "+split",
        "-Oz",
        "-o",
        "selected",
        "-S",
        "split.tsv",
        "-k",
        "FMT/GT,PS",
        "-i",
        'GT="het"',
        "--write-index=tbi",
    ]
    print("[SelectGenotypes] Selecting biallelic heterozygous SNPs.", flush=True)
    with subprocess.Popen([*view, str(vcf)], stdout=subprocess.PIPE) as source:
        try:
            subprocess.run(split, stdin=source.stdout, check=True)
        finally:
            source.stdout.close()
        if source.wait():
            raise SystemExit("bcftools view failed. Sample VCFs can be incomplete.")

    for i, sample in enumerate(samples):
        path = Path(f"selected/{i:06d}.vcf.gz")
        with pysam.VariantFile(str(path)) as selected:
            if list(selected.header.samples) != [sample]:
                parser.error(f"The output sample does not match input {i + 1}.")
            if selected.index is None or not selected.index.keys():
                parser.error(
                    f"No indexed hets for input {i + 1}. Check GT and FILTER."
                )


if __name__ == "__main__":
    main()
