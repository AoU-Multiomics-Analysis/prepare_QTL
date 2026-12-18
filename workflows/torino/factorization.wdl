version 1.0

workflow TorinoFactorization {
    input {
        File matrix_archive
        File gene_index
        File filter_stats
        File sample_order
        Int min_counts
        Int k
        String docker_image
        Array[String]? gene_ids
        Int seed = 1
        Int memory_gb = 16
        Int extra_disk_gb = 20
    }

    call FactorizeGenes {
        input:
            matrix_archive = matrix_archive,
            gene_index = gene_index,
            filter_stats = filter_stats,
            sample_order = sample_order,
            min_counts = min_counts,
            k = k,
            docker_image = docker_image,
            gene_ids = gene_ids,
            seed = seed,
            memory_gb = memory_gb,
            extra_disk_gb = extra_disk_gb
    }

    output {
        File fits = FactorizeGenes.fits
    }

    parameter_meta {
        matrix_archive: "One filtered matrix TAR from TorinoGeneMatrices."
        gene_index: "Step 3 gene index for the same archive."
        filter_stats: "Use the matching batch_filter_stats file from Step 3."
        sample_order: "Sample order from the same Step 3 run."
        min_counts: "Use the same count threshold as Step 3."
        k: "Number of factors per gene."
        gene_ids: "Omit for all retained genes. Otherwise give a nonempty list of exact IDs from the index."
        docker_image: "Torino factorization image with the Python and R scripts. Use the tested digest."
    }
}

# A parent workflow can import this task and pass one batch from a chromosome merge.
task FactorizeGenes {
    input {
        File matrix_archive
        File gene_index
        File filter_stats
        File sample_order
        Int min_counts
        Int k
        String docker_image
        Array[String]? gene_ids
        Int seed = 1
        Int memory_gb = 16
        Int extra_disk_gb = 20
        String output_prefix = ""
    }

    Int disk_gb = ceil(size([matrix_archive, gene_index, filter_stats, sample_order], "GB")) + extra_disk_gb

    command <<<
        set -euo pipefail
        echo "stage=FactorizeGenes start_time=$(date -u +%FT%TZ) dimensions=k~{k} seed=~{seed}"
        export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 RCPP_PARALLEL_NUM_THREADS=1
        prefix='~{sub(output_prefix, "'", "'\"'\"'")}'
        if [[ -n "$prefix" && ! "$prefix" =~ ^[A-Za-z0-9_][A-Za-z0-9_.-]*\.$ ]]; then
            echo "Invalid output prefix" >&2
            exit 1
        fi
        selection=(--all-genes)
        if ~{true="true" false="false" defined(gene_ids)}; then
            selection=(--gene-list '~{write_lines(select_first([gene_ids, []]))}' \
                       --gene-count ~{length(select_first([gene_ids, []]))})
        fi
        python3 "${TORINO_HOME:-/opt/torino}/factorize.py" \
            --matrix-archive '~{sub(matrix_archive, "'", "'\"'\"'")}' \
            --gene-index '~{sub(gene_index, "'", "'\"'\"'")}' \
            --filter-stats '~{sub(filter_stats, "'", "'\"'\"'")}' \
            --sample-order '~{sub(sample_order, "'", "'\"'\"'")}' \
            --min-counts ~{min_counts} --k ~{k} --seed ~{seed} \
            "${selection[@]}" --out-dir fits
        COPYFILE_DISABLE=1 tar -cf "${prefix}fits.tar" -C fits .
        echo "stage=FactorizeGenes completion_time=$(date -u +%FT%TZ) elapsed_seconds=$SECONDS outputs=${prefix}fits.tar"
    >>>

    output {
        File fits = "~{output_prefix}fits.tar"
    }

    runtime {
        docker: docker_image
        cpu: 1
        memory: "~{memory_gb} GB"
        disks: "local-disk ~{disk_gb} SSD"
        preemptible: 0
    }
}
