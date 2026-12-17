"""Create synthetic Cromwell inputs or check the workflow results."""

import csv
import json
from pathlib import Path
import sys

import pysam


def make_bam(name, alternate):
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "chr1", "LN": 1000}],
        "RG": [{"ID": "lane1", "SM": name}],
    }
    path = Path(f"{name}.bam").absolute()
    with pysam.AlignmentFile(str(path), "wb", header=header) as bam:
        for mate in [False, True]:
            for i in range(11):
                read = pysam.AlignedSegment()
                read.query_name = f"pair{i}"
                read.flag = (147 if mate else 99) | (1024 if i == 10 else 0)
                read.reference_id = read.next_reference_id = 0
                read.reference_start = 200 if mate else 90
                read.next_reference_start = 90 if mate else 200
                read.template_length = -160 if mate else 160
                read.mapping_quality = 255
                read.cigarstring = "50M" if mate else "15M10N35M"
                bases = list("A" * 50)
                if not mate and i < alternate:
                    for offset in [10, 20, 30]:
                        bases[offset] = "G"
                read.query_sequence = "".join(bases)
                read.query_qualities = [40] * 50
                read.set_tag("AS", 50)
                read.set_tag("RG", "lane1")
                bam.write(read)
    pysam.index(str(path))
    return {"bam": str(path), "bai": str(path) + ".bai"}


def make_inputs(image):
    cohort = Path("cohort.vcf").absolute()
    cohort.write_text("""##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000>
##contig=<ID=chr1_alt,length=1000>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">
##FILTER=<ID=LowQual,Description="Low quality">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tFIRST\tSECOND\tOTHER
chr1\t101\t.\tA\tG\t60\tPASS\t.\tGT:PS\t0/0:.\t0|1:101\t0/1:.
chr1\t121\t.\tA\tG\t60\tPASS\t.\tGT:PS\t0/1:.\t0/1:.\t1/1:.
chr1\t131\t.\tA\tG\t60\tPASS\t.\tGT:PS\t0/1:.\t1/1:.\t0/1:.
chr1\t135\t.\tA\tG\t10\tLowQual\t.\tGT\t0/1\t0/1\t0/1
chr1\t138\t.\tA\tG,T\t60\tPASS\t.\tGT\t0/2\t0/1\t0/1
chr1\t139\t.\tA\tAG\t60\tPASS\t.\tGT\t0/1\t0/1\t0/1
chr1_alt\t12\t.\tA\tG\t60\tPASS\t.\tGT\t0/0\t0/1\t0/0
""")
    vcf = pysam.tabix_index(str(cohort), preset="vcf", csi=True)
    inputs = {
        "Phaser.cohort_vcf": vcf,
        "Phaser.cohort_index": vcf + ".csi",
        "Phaser.samples": [
            {"vcf_sample": "SECOND", "bam_sample": "sm1", **make_bam("sm1", 5)},
            {"vcf_sample": "FIRST", **make_bam("FIRST", 3)},
        ],
        "Phaser.docker_image": image,
        "Phaser.phaser_threads": 1,
    }
    Path("inputs.json").write_text(json.dumps(inputs, indent=2))


def verify():
    metadata = json.loads(Path("metadata.json").read_text())
    assert metadata["status"] == "Succeeded"
    assert len(metadata["calls"]["Phaser.SelectGenotypes"]) == 1
    outputs = metadata["outputs"]
    assert outputs["Phaser.vcf_samples"] == ["SECOND", "FIRST"]
    for key, paths in outputs.items():
        if key != "Phaser.vcf_samples":
            assert len(paths) == 2 and all(Path(p).stat().st_size for p in paths), key
    for i, (sample, sites, alt) in enumerate(
        [("SECOND", [101, 121], 5), ("FIRST", [121, 131], 3)]
    ):
        with open(outputs["Phaser.qc"][i]) as qc:
            (summary,) = csv.DictReader(qc, delimiter="\t")
            assert summary["vcf_sample"] == sample
            assert int(summary["omitted_contigs"]) == 1 - i
            assert int(summary["input_phased"]) == 1 - i
            assert int(summary["input_unphased"]) == i + 1
            assert (
                summary["selected_hets"]
                == summary["covered_hets"]
                == summary["local_phased_hets"]
                == "2"
            )
            assert summary["local_blocks"] == "1"
        with open(outputs["Phaser.allelic_counts"][i]) as counts:
            rows = list(csv.DictReader(counts, delimiter="\t"))
            assert [int(r["position"]) for r in rows] == sites
            assert all(
                (int(r["refCount"]), int(r["altCount"])) == (10 - alt, alt)
                for r in rows
            )
        with open(outputs["Phaser.haplotypic_counts"][i]) as counts:
            (block,) = csv.DictReader(counts, delimiter="\t")
            assert sorted([int(block["aCount"]), int(block["bCount"])]) == [
                alt,
                10 - alt,
            ]
        with pysam.VariantFile(
            outputs["Phaser.annotated_vcfs"][i],
            index_filename=outputs["Phaser.annotated_indexes"][i],
        ) as vcf:
            assert list(vcf.header.samples) == [sample]
            rows = list(vcf.fetch("chr1"))
            assert [r.pos for r in rows] == sites
            calls = [r.samples[sample] for r in rows]
            assert [g.phased for g in calls] == [i == 0, False]
            assert all(g["GT"] == (0, 1) and "|" in g["PG"] for g in calls)
            assert calls[0]["PI"] and calls[0]["PI"] == calls[1]["PI"]
            if i == 0:
                assert calls[0]["PS"] == 101
    print("Verified sample order, GT, PS, local phase and read counts.")


if __name__ == "__main__":
    if sys.argv[1:] == ["check"]:
        verify()
    elif len(sys.argv) == 3 and sys.argv[1] == "make":
        make_inputs(sys.argv[2])
    else:
        sys.exit("Use smoke.py make IMAGE or smoke.py check.")
