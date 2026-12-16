include { AGAT_CONVERTSPGFF2TSV     }                     from '../../../modules/nf-core/agat/convertspgff2tsv/main'
include { ARRIBA_VISUALISATION     }                      from '../../../modules/nf-core/arriba/visualisation/main'
include { CAT_CAT }                                       from '../../../modules/nf-core/cat/cat/main'
include { VCF_COLLECT }                                   from '../../../modules/local/vcf_collect/main'
include { FUSIONINSPECTOR     }                           from '../../../modules/nf-core/fusioninspector/main'

workflow FUSIONINSPECTOR_WORKFLOW {
    take:
        reads
        fusion_list
        fusion_list_filtered
        fusionreport_out
        fusionreport_csv
        bam_sorted_indexed
        ch_gtf
        ch_arriba_ref_protein_domains
        ch_arriba_ref_cytobands
        ch_hgnc_ref
        ch_hgnc_date
        ch_starfusion_ref
        skip_vis
        skip_vcf
        tools_cutoff
        whitelist

    main:
        ch_arriba_visualisation = channel.empty()

        ch_fusion_list = ( tools_cutoff > 1 ? fusion_list_filtered : fusion_list )

        if (whitelist)  {
            ch_whitelist = ch_fusion_list.combine(channel.value(file(whitelist, checkIfExists:true)))
                            .map { meta, fusions, whitelist_file -> [ meta, [fusions, whitelist_file] ] }

            CAT_CAT(ch_whitelist) // fusioninspector takes care of possible duplicates
            ch_reads_fusion = reads.join(CAT_CAT.out.file_out )
        }
        else {
            ch_reads_fusion = reads.join(ch_fusion_list)
        }

        // FusionInspector fails when it can't test any of the fusions, so skip it for those samples
        def ch_annotated_genes = ch_starfusion_ref.map { _meta, reference -> [ [names: readAnnotatedGenes(reference)] ] }
        def ch_fusioninspector_input = ch_reads_fusion
            .combine(ch_annotated_genes)
            .branch { meta, sample_reads, fusions, genes ->
                testable: hasTestableFusions(fusions, genes.names)
                    return [ meta, sample_reads, fusions ]
                not_testable: true
                    return meta
            }
        ch_fusioninspector_input.not_testable
            .subscribe { meta -> log.warn("FUSIONINSPECTOR can't test any fusion of sample '${meta.id}', because they are within a single gene or their genes are missing from the STAR-Fusion reference. Skipping FUSIONINSPECTOR and its VCF and visualisation steps for this sample.") }

        FUSIONINSPECTOR( ch_fusioninspector_input.testable, ch_starfusion_ref)

        // Stub runs create empty files, which would otherwise keep the visualisation out of the stub tests
        def tsv_nonempty = FUSIONINSPECTOR.out.tsv.filter { _meta, file -> workflow.stubRun || (file.exists() && file.size() > 0) }
        def tsv_abridged_nonempty = FUSIONINSPECTOR.out.abridged_tsv.filter { _meta, file -> file.exists() && file.size() > 0 }
        def gtf_nonempty = FUSIONINSPECTOR.out.out_gtf.filter { _meta, file -> file.exists() && file.size() > 0 }
        FUSIONINSPECTOR.out.tsv
            .filter { _meta, file -> !workflow.stubRun && (!file.exists() || file.size() == 0) }
            .subscribe { meta, _file -> log.warn("FUSIONINSPECTOR confirmed no fusions for sample '${meta.id}', skipping its VCF and visualisation steps.") }
        if (
            !skip_vcf
        ) {
            AGAT_CONVERTSPGFF2TSV(gtf_nonempty)

            fusion_data = tsv_abridged_nonempty
                .join(AGAT_CONVERTSPGFF2TSV.out.tsv)
                .join(fusionreport_out)
                .join(fusionreport_csv)

            VCF_COLLECT(fusion_data, ch_hgnc_ref, ch_hgnc_date)
        }
        if (
            !skip_vis
        ) {
            ch_bam_sorted_indexed_fusions = bam_sorted_indexed.join(tsv_nonempty)
            ARRIBA_VISUALISATION(
                ch_bam_sorted_indexed_fusions,
                ch_gtf,
                ch_arriba_ref_protein_domains.map { it -> [[id:it.name], it]},
                ch_arriba_ref_cytobands.map { it -> [[id:it.name], it]}
            )
            ch_arriba_visualisation = ARRIBA_VISUALISATION.out.pdf
        }

    emit:
        ch_arriba_visualisation = ch_arriba_visualisation
}

// Get the IDs and names of the genes in the annotation that FusionInspector uses
def readAnnotatedGenes(reference) {
    def gene_spans = reference.resolve('ref_annot.gtf.gene_spans')
    if (!gene_spans.exists()) {
        return [] as Set
    }
    return gene_spans.readLines()
        .collect { line -> line.split('\t') }
        .findAll { columns -> columns.size() > 5 }
        .collectMany { columns -> [ columns[0], columns[5] ] }
        .toSet()
}

// Check if FusionInspector can test at least one fusion in the list.
// It ignores fusions of a gene with itself and fusions with genes that are not annotated.
def hasTestableFusions(fusion_list, annotated_genes) {
    def fusions = fusion_list.readLines()
        .findAll { line -> line.trim() && !line.startsWith('#') }
        .collect { line -> line.tokenize()[0].split(/--|::/).toList() }

    // Leave empty lists and other formats to FusionInspector
    if (!fusions || fusions.any { genes -> genes.size() != 2 }) {
        return true
    }

    return fusions.any { genes ->
        genes[0] != genes[1] && (!annotated_genes || genes.every { gene ->
            // FusionInspector can split readthrough genes into their parts
            gene in annotated_genes || gene.tokenize('-').every { part -> part in annotated_genes }
        })
    }
}
