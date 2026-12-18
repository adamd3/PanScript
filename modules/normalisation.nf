process DESEQ_NORMALISE_COUNTS {
    tag "$merged_counts"
    label 'process_single'
    publishDir "${params.outdir}/gene_counts", mode: params.publish_dir_mode

    input:
    tuple path(merged_counts), path(merged_lens), path(merged_gene_lengths)
    path meta_merged
    path gpa_file

    output:
    path 'norm_counts.tsv', emit: norm_counts
    path 'ntpm.tsv', emit: ntpm
    path 'raw_counts.tsv', emit: scaled_counts
    path 'size_factors.tsv', emit: size_factors
    path 'gene_info.tsv', emit: gene_info
    stdout emit: message

    script:
    """
    DESeq2_normalise_counts.R \
        -c $merged_counts \
        -l $merged_lens \
        -L $merged_gene_lengths \
        -m $meta_merged \
        -g $gpa_file \
        -o ./
    """
}
