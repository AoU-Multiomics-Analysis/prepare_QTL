version 1.0

import "MethBat_jointseg_bychromosome.wdl" as segmentation alias RuntimeAttr as SegmentationRuntimeAttr
import "MethBat_jointseg_merge_files.wdl" as aggregation alias RuntimeAttr as MergeRuntimeAttr

workflow MethBat_jointseg_genomewide {
    meta {
        description: "Run MethBat joint segmentation for each selected chromosome and merge the results."
    }

    input {
        File manifest_file
        String prefix
        # List each chromosome once. Use the names in the input BED files.
        Array[String]+ chromosomes = [
            "chr1", "chr2", "chr3", "chr4", "chr5", "chr6", "chr7", "chr8",
            "chr9", "chr10", "chr11", "chr12", "chr13", "chr14", "chr15", "chr16",
            "chr17", "chr18", "chr19", "chr20", "chr21", "chr22", "chrX", "chrY", "chrM"
        ]

        # Resource settings apply to each segmentation task.
        Int threads = 16
        Int? mem_gb
        Int? disk_gb
        # Optional Google Compute Engine VM type for each selected chromosome.
        String? predefined_machine_type
        # Set to 0 to detect available CPUs. If unset, named VMs use detection
        # and custom VMs use 32 workers.
        Int? download_parallelism
        Int preemptible_tries = 3
        SegmentationRuntimeAttr? segmentation_runtime_attr_override
        MergeRuntimeAttr? merge_runtime_attr_override

        Boolean allow_full_file_fallback = false
        String? gcs_billing_project
        Int min_cpgs = 20
        Int? min_cohort_median_depth
        Float target_confidence = 0.99
        Boolean condense_bed_labels = false
        Boolean enable_nodata_segments = false
        # Add tabix indexes to the compressed genome-wide BED and bedGraph files.
        Boolean bgzip_and_index = false
        Boolean merge_adjacent_segments = true
        String adjacent_merge_mode = "two_pass"
        Int adjacent_merge_max_gap_bp = 1000
        # Restrict the ASM bedGraph output to autosomes.
        Boolean autosomal_asm_only = false
    }

    parameter_meta {
        merge_adjacent_segments: "Write extra bedGraphs after merging nearby fitted intervals."
        adjacent_merge_mode: "Use two_pass for the native labeled groups followed by a five-point merge. Use one_pass for the earlier workflow rule."
        adjacent_merge_max_gap_bp: "Maximum gap in base pairs for score-based joins on the same chromosome."
    }

    scatter (chromosome in chromosomes) {
        call segmentation.MethBat_jointseg as segment_chromosome {
            input:
                manifest_file = manifest_file,
                prefix = prefix + "." + chromosome,
                chromo = chromosome,
                threads = threads,
                mem_gb = mem_gb,
                disk_gb = disk_gb,
                predefined_machine_type = predefined_machine_type,
                download_parallelism = download_parallelism,
                preemptible_tries = preemptible_tries,
                allow_full_file_fallback = allow_full_file_fallback,
                gcs_billing_project = gcs_billing_project,
                min_cpgs = min_cpgs,
                min_cohort_median_depth = min_cohort_median_depth,
                target_confidence = target_confidence,
                condense_bed_labels = condense_bed_labels,
                enable_nodata_segments = enable_nodata_segments,
                runtime_attr_override = segmentation_runtime_attr_override
        }

        Boolean is_autosome = sub(chromosome, "^(chr)?([1-9]|1[0-9]|2[0-2])$", "") != chromosome
        if (!autosomal_asm_only || is_autosome) {
            File selected_asm_bedgraph = segment_chromosome.asm_bedgraph
            String asm_chromosome = chromosome
        }
    }

    call aggregation.MethBat_jointseg_merge_files as merge_chromosomes {
        input:
            meth_regions_beds = segment_chromosome.meth_regions_bed,
            combined_methyl_bedgraphs = segment_chromosome.combined_methyl_bedgraph,
            asm_bedgraphs = select_all(selected_asm_bedgraph),
            segmentation_cpg_masks = segment_chromosome.segmentation_cpg_mask,
            chromosome_labels = object {
                meth_regions: chromosomes,
                combined_methyl: chromosomes,
                asm: select_all(asm_chromosome)
            },
            prefix = prefix,
            bgzip_and_index = bgzip_and_index,
            merge_adjacent_segments = merge_adjacent_segments,
            adjacent_merge_mode = adjacent_merge_mode,
            adjacent_merge_max_gap_bp = adjacent_merge_max_gap_bp,
            unversioned_bedgraph_score_units = "fraction",
            runtime_attr_override = merge_runtime_attr_override
    }

    output {
        # The coordinate TSV contains the segmentation intervals and their labels.
        File meth_regions_profile_tsv = merge_chromosomes.meth_regions_profile_tsv

        File meth_regions_bed_gz = merge_chromosomes.meth_regions_bed_gz
        File? meth_regions_bed_tbi = merge_chromosomes.meth_regions_bed_tbi
        File combined_methyl_bedgraph_gz = select_first([merge_chromosomes.combined_methyl_bedgraph_gz])
        File? combined_methyl_bedgraph_tbi = merge_chromosomes.combined_methyl_bedgraph_tbi
        File? combined_methyl_adjacent_bedgraph_gz = merge_chromosomes.combined_methyl_adjacent_bedgraph_gz
        File? combined_methyl_adjacent_bedgraph_tbi = merge_chromosomes.combined_methyl_adjacent_bedgraph_tbi
        File? combined_methyl_adjacent_merge_summary_tsv = merge_chromosomes.combined_methyl_adjacent_merge_summary_tsv
        File? combined_methyl_adjacent_cpg_counts_tsv_gz = merge_chromosomes.combined_methyl_adjacent_cpg_counts_tsv_gz
        Array[File] combined_methyl_adjacent_segmentation_cpg_masks = merge_chromosomes.combined_methyl_adjacent_segmentation_cpg_masks
        File? asm_bedgraph_gz = merge_chromosomes.asm_bedgraph_gz
        File? asm_bedgraph_tbi = merge_chromosomes.asm_bedgraph_tbi
        File? asm_adjacent_bedgraph_gz = merge_chromosomes.asm_adjacent_bedgraph_gz
        File? asm_adjacent_bedgraph_tbi = merge_chromosomes.asm_adjacent_bedgraph_tbi
        File? asm_adjacent_merge_summary_tsv = merge_chromosomes.asm_adjacent_merge_summary_tsv
        File? asm_adjacent_cpg_counts_tsv_gz = merge_chromosomes.asm_adjacent_cpg_counts_tsv_gz
        Array[File] asm_adjacent_segmentation_cpg_masks = merge_chromosomes.asm_adjacent_segmentation_cpg_masks

        Array[File] jointseg_logs = segment_chromosome.jointseg_log
        Array[File] segmentation_cpg_masks = segment_chromosome.segmentation_cpg_mask
    }
}
