/*
 * Build one kallisto index per isolate (dna_sample_id) from its FASTA. Samples from the same isolate
 * (replicates, conditions) share it, and so do CHECK_STRANDEDNESS and
 * KALLISTO_QUANT.
 */
process KALLISTO_INDEX {
    tag "$fasta.name"
    label 'process_low'

    input:
    tuple val(key), path(fasta)

    output:
    tuple val(key), path("${fasta.baseName}.kidx"), emit: index

    script:
    """
    kallisto index -k ${params.kmer_size} -i ${fasta.baseName}.kidx $fasta
    """
}


process KALLISTO_QUANT {
    tag "$meta.sample_id"
    label 'process_high'
    publishDir "${params.outdir}/kallisto_quant", mode: params.publish_dir_mode

    input:
    tuple val(meta), path(reads), path(index), val(strandedness)

    output:
    path "kallisto_${meta.sample_id}", emit: kallisto_out_dirs
    path "${meta.sample_id}.kallisto.log", emit: log

    script:
    def name       = task.ext.prefix ?: "${meta.sample_id}"
    def strand_arg = ['', '--fr-stranded', '--rf-stranded'][strandedness as int]
    // fragment length mean/sd are estimated from paired-end data, but must be
    // given for single-end reads
    // (per sample: from the metadata, else --fragment_len/--fragment_sd)
    // --single-overhang (default on, --single_overhang false to turn off) keeps
    // reads whose assumed fragment would run past the end of a gene, so genes
    // shorter than the fragment length aren't undercounted
    def overhang   = params.single_overhang.toString() == 'true' ? ' --single-overhang' : ''
    def single_arg = meta.paired_end ? '' : "--single -l ${meta.fragment_len} -s ${meta.fragment_sd}${overhang}"
    """
    kallisto quant -t $task.cpus -i $index \\
        $strand_arg $single_arg \\
        -o kallisto_${name} $reads \
        2> ${name}.kallisto.log || { cat ${name}.kallisto.log >&2; exit 1; }
    cat ${name}.kallisto.log >&2
    """
}


process MERGE_COUNTS_AND_LENS {
    tag "merge_counts_and_lens"
    label 'process_single'
    publishDir "${params.outdir}/kallisto_quant", mode: params.publish_dir_mode, pattern: 'kallisto_merged_*'
    publishDir "${params.outdir}/gene_counts", mode: params.publish_dir_mode, pattern: 'n_loci.tsv'

    input:
    path gpa_file
    path kallisto_dirs
    path meta_merged

    output:
    tuple path('kallisto_merged_counts_*.tsv'), path('kallisto_merged_lens_*.tsv'), path('kallisto_merged_gene_lengths_*.tsv'), emit: kallisto_merged_out
    path 'n_loci.tsv', emit: n_loci

    script:
    def counts_file = "kallisto_merged_counts_${gpa_file.baseName}_${meta_merged.baseName}.tsv"
    def lens_file = "kallisto_merged_lens_${gpa_file.baseName}_${meta_merged.baseName}.tsv"
    def gene_lens_file = "kallisto_merged_gene_lengths_${gpa_file.baseName}_${meta_merged.baseName}.tsv"
    """
    merge_kallisto_counts.py \
        --gene_presence_absence=$gpa_file \
        --metadata_merged=$meta_merged \
        --outf=${counts_file} \
        --n_loci_outf=n_loci.tsv

    merge_kallisto_lens.py \
        --gene_presence_absence=$gpa_file \
        --metadata_merged=$meta_merged \
        --outf=${lens_file}

    merge_kallisto_lens.py \
        --gene_presence_absence=$gpa_file \
        --metadata_merged=$meta_merged \
        --field=length \
        --outf=${gene_lens_file}
    """
}


/*
 * Infer library strandedness from a subsample of reads (first N reads,
 * pseudoaligned with --fr-stranded and with --rf-stranded) and warn if it
 * disagrees with params.strandedness. Does not change any quantification.
 */
process CHECK_STRANDEDNESS {
    tag "$meta.sample_id"
    label 'process_low'

    input:
    tuple val(meta), path(reads), path(index)

    output:
    path "${meta.sample_id}.strandedness.tsv", emit: result
    stdout emit: message

    script:
    def name   = meta.sample_id
    def overhang = params.single_overhang.toString() == 'true' ? ' --single-overhang' : ''
    def single   = meta.paired_end ? "" : "--single -l ${meta.fragment_len} -s ${meta.fragment_sd}${overhang}"
    """
    strandedness_check.py subsample --n ${params.strandedness_check_reads} --out sub $reads
    for mode in fr rf; do
        kallisto quant -t $task.cpus -i $index --\${mode}-stranded $single \\
            -o q_\${mode} sub_*.fq.gz > kallisto_\${mode}.log 2>&1
    done
    strandedness_check.py infer \\
        --fr q_fr/run_info.json --rf q_rf/run_info.json \\
        --sample '${name}' --specified ${params.strandedness} \\
        --out ${name}.strandedness.tsv
    """
}


/*
 * Combine the per-sample strandedness checks into one table. With
 * --strandedness auto, samples whose strandedness couldn't be determined get
 * the value shared by all determined samples (warning); the run stops if
 * those disagree or none was determined.
 */
process RESOLVE_STRANDEDNESS {
    tag "strandedness"
    publishDir "${params.outdir}/pipeline_info", mode: params.publish_dir_mode

    input:
    path tables

    output:
    path "strandedness_check.tsv", emit: table
    stdout emit: message

    script:
    """
    strandedness_check.py resolve --out strandedness_check.tsv $tables
    """
}


/*
 * Optional (--reference_isolate): how much of each sample's expression falls in
 * gene groups that a nominated reference isolate lacks, i.e. what quantifying
 * against that single reference would miss (missing genes only; divergence
 * within shared genes is not measured).
 */
process REFERENCE_DIAGNOSTIC {
    tag "${params.reference_isolate}"
    label 'process_single'
    publishDir "${params.outdir}/reference_diagnostic", mode: params.publish_dir_mode

    input:
    path gpa_file
    tuple path(merged_counts), path(merged_lens), path(merged_gene_lengths)
    path meta_merged

    output:
    path 'reference_diagnostic_samples.tsv', emit: samples
    path 'reference_diagnostic_groups.tsv', emit: groups
    stdout emit: message

    script:
    """
    reference_diagnostic.py \
        --gene_presence_absence $gpa_file \
        --merged_counts $merged_counts \
        --metadata $meta_merged \
        --reference '${params.reference_isolate}' \
        --out_prefix reference_diagnostic
    """
}
