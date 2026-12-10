#!/usr/bin/env nextflow
/*
 * Vibrio genome annotation + phylogenomics
 *
 *   BAKTA       annotate your genomes (and the relatives, when the Panaroo tree is requested)
 *   PANAROO     pangenome + core-gene alignment       -> best resolution within/among close species
 *   GTOTREE     ~172 Gammaproteobacteria single-copy genes (protein) -> robust across the genus
 *   IQTREE      ML tree (ModelFinder + 1000 UFBoot + 1000 SH-aLRT) for each alignment
 *   LABEL_TREE  swap accessions for species/strain names
 *
 * Run: see README.md
 */
nextflow.enable.dsl = 2

def sampleId(f) { f.simpleName.replaceAll(/[^A-Za-z0-9_-]/, '_') }

process BAKTA {
    tag "$id"
    publishDir "${params.outdir}/${is_query ? 'bakta' : 'bakta_relatives'}", mode: 'copy'

    input:
    tuple val(id), val(is_query), path(fasta)
    path db

    output:
    path "${id}/${id}.gff3", emit: gff
    path "${id}",            emit: dir

    script:
    """
    bakta \\
        --db ${db} \\
        --output ${id} \\
        --prefix ${id} \\
        --threads ${task.cpus} \\
        ${is_query ? '' : '--skip-plot'} \\
        ${params.bakta_args} \\
        ${fasta}
    """
}

process PANAROO {
    publishDir "${params.outdir}/panaroo", mode: 'copy'

    input:
    path gffs

    output:
    path "panaroo_out",        emit: dir
    path "core_alignment.aln", emit: aln

    script:
    """
    mkdir -p panaroo_out
    panaroo \\
        -i ${gffs} \\
        -o panaroo_out \\
        --clean-mode ${params.panaroo_mode} \\
        --remove-invalid-genes \\
        -a core --aligner mafft \\
        --core_threshold ${params.core_threshold} \\
        -t ${task.cpus}

    if [ -s panaroo_out/core_gene_alignment_filtered.aln ]; then
        cp panaroo_out/core_gene_alignment_filtered.aln core_alignment.aln
    else
        cp panaroo_out/core_gene_alignment.aln core_alignment.aln
    fi
    """
}

process GTOTREE {
    publishDir "${params.outdir}/gtotree", mode: 'copy'

    input:
    path fastas, stageAs: 'in/*'

    output:
    path "gtotree_out",       emit: dir
    path "scg_alignment.faa", emit: aln

    script:
    """
    # GToTree downloads its HMM sets on first use and needs a WRITABLE directory.
    # The container is read-only, so use a persistent folder on the project filesystem
    # (bound into the container via containerOptions in nextflow.config).
    export GToTree_HMM_dir="${params.gtotree_hmm_dir}/"

    # Give every genome the same id the rest of the pipeline uses
    mkdir genomes
    for f in in/*; do
        b=\$(basename "\$f"); id=\${b%%.*}; id=\${id//[^A-Za-z0-9_-]/_}
        cp -L "\$f" "genomes/\${id}.fasta"
    done
    ls -d \$PWD/genomes/*.fasta > fasta_files.txt

    GToTree \\
        -f fasta_files.txt \\
        -H ${params.gtotree_hmm} \\
        -G ${params.gtotree_min_hits} \\
        -j ${task.cpus} \\
        -o gtotree_out

    aln=\$(ls gtotree_out/Aligned_SCGs*.faa 2>/dev/null | head -n1 || true)
    if [ -z "\$aln" ]; then
        echo "GToTree finished but produced no Aligned_SCGs*.faa; see gtotree_out/ and .command.out" >&2
        exit 1
    fi
    cp "\$aln" scg_alignment.faa
    """
}

process IQTREE {
    tag "$name"
    publishDir "${params.outdir}/trees", mode: 'copy'

    input:
    tuple val(name), path(aln)
    val outgroup

    output:
    tuple val(name), path("${name}.treefile"), emit: tree
    path "${name}.*",                          emit: all

    script:
    """
    IQ=\$(command -v iqtree3 || command -v iqtree2 || command -v iqtree)
    OG=""
    if [ -n "${outgroup}" ] && grep -qx ">${outgroup}" ${aln}; then
        OG="-o ${outgroup}"
    else
        echo "Outgroup '${outgroup}' not in alignment; tree left unrooted" >&2
    fi
    \$IQ -s ${aln} -m ${params.iqtree_model} -B 1000 --alrt 1000 \\
        -T ${task.cpus} --prefix ${name} \$OG ${params.iqtree_args}
    """
}

process LABEL_TREE {
    tag "$name"
    publishDir "${params.outdir}/trees", mode: 'copy'

    input:
    tuple val(name), path(tree)
    path labels

    output:
    path "${name}.labeled.treefile"

    script:
    """
    label_tree.py --tree ${tree} --labels ${labels} --out ${name}.labeled.treefile
    """
}

workflow {
    def methods = params.tree_method == 'both' ? ['panaroo', 'gtotree'] : [params.tree_method]
    if (!methods.every { it in ['panaroo', 'gtotree', 'none'] })
        error "--tree_method must be panaroo, gtotree, both or none"

    db = file(params.bakta_db, checkIfExists: true)
    file(params.gtotree_hmm_dir).mkdirs()   // must exist before it is bound into the GToTree container

    queries   = Channel.fromPath(params.genomes, checkIfExists: true)
                       .map { f -> tuple(sampleId(f), true, f) }
    relatives = params.relatives && !('none' in methods)
                    ? Channel.fromPath(params.relatives, checkIfExists: true).map { f -> tuple(sampleId(f), false, f) }
                    : Channel.empty()

    // Relatives only need Bakta when the Panaroo (core-gene) tree is requested
    // --core_alignment <file>: reuse an existing Panaroo core alignment and skip Bakta-on-relatives + Panaroo
    def have_aln = params.core_alignment ? true : false
    BAKTA(queries.mix('panaroo' in methods && !have_aln ? relatives : Channel.empty()), db)

    alignments = Channel.empty()
    if ('panaroo' in methods) {
        if (have_aln) {
            alignments = alignments.mix(Channel.fromPath(params.core_alignment, checkIfExists: true).map { a -> tuple('core_genome', a) })
        } else {
            PANAROO(BAKTA.out.gff.collect())
            alignments = alignments.mix(PANAROO.out.aln.map { a -> tuple('core_genome', a) })
        }
    }
    if ('gtotree' in methods) {
        GTOTREE(queries.mix(relatives).map { id, q, f -> f }.collect())
        alignments = alignments.mix(GTOTREE.out.aln.map { a -> tuple('gtotree_scg', a) })
    }

    if (!('none' in methods)) {
        def ogFile   = file(params.outgroup_file)
        def outgroup = params.outgroup ?: (ogFile.exists() ? ogFile.text.trim() : '')
        IQTREE(alignments, outgroup)

        def labels = file(params.labels)
        if (labels.exists()) LABEL_TREE(IQTREE.out.tree, labels)
    }
}
