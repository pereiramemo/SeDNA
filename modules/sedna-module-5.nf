// ─────────────────────────────────────────────────────────────────────────────
// MODULE 5: BGC embeddings from the dereplicated catalog (MMseqs2 ORF clusters)
// Input:  module-4-dereplication dirs of all samples (collected)
// Output: module-5-mmseqs2/{orfs/,clusters/,vectors/}
//         One task for the whole run: all the BGCs are clustered together, so
//         the vocabulary is shared and the vectors of different samples are
//         comparable
// ─────────────────────────────────────────────────────────────────────────────

process MODULE5_MMSEQS2 {

    container "ghcr.io/pereiramemo/sedna/module-5:latest"
    publishDir "${params.output_dir}/intermediate/",
           mode: params.publish_mode,
           enabled: true

    input:
    // Each module 4 task emits a dir called <sample>; stageAs numbers them
    // (derep_1, derep_2, ...) so they can sit side by side. The BGCs are read
    // from the GBK file names (bgc_id), not from the dir names, so the
    // numbering does not reach the output.
    path(derep_dirs, stageAs: "derep_*")
    // opts: the params this script uses (built in sedna.nf). They come in as an
    // input so that they are part of the task hash: Nextflow does not hash
    // param values read inside the script, and -resume would reuse stale results
    val(opts)

    output:
    path("module-5-mmseqs2"), emit: embeddings

    script:
    def input_dirs = [derep_dirs].flatten().join(' ')
    """
    sedna-module-5.py \
        --input_dirs     ${input_dirs} \
        --derep_version  ${opts.derep_version} \
        --identities     ${opts.identities} \
        --coverage       ${opts.coverage} \
        --minhash_bits   ${opts.minhash_bits} \
        --seed           ${opts.seed} \
        --nslots         ${task.cpus} \
        --output_dir     module-5-mmseqs2 \
        --overwrite
    """
}
