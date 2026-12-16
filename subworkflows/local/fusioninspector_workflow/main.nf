include { AGAT_CONVERTSPGFF2TSV     }                     from '../../../modules/nf-core/agat/convertspgff2tsv/main'
include { ARRIBA_VISUALISATION     }                      from '../../../modules/nf-core/arriba/visualisation/main'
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

        if (whitelist) {
            def whitelist_fusions = file(whitelist, checkIfExists:true).text
            // The newline keeps the last and first fusions apart if a file doesn't end with one.
            // FusionInspector ignores empty lines and duplicate fusions.
            def ch_combined_lists = ch_fusion_list
                .collectFile { meta, fusions -> [ "${meta.id}.tsv", "${fusions.text}\n${whitelist_fusions}" ] }
                .map { fusions -> [ fusions.baseName, fusions ] }
            ch_fusion_list = ch_fusion_list
                .map { meta, _fusions -> [ meta.id, meta ] }
                .join(ch_combined_lists, failOnMismatch:true, failOnDuplicate:true)
                .map { _id, meta, fusions -> [ meta, fusions ] }
        }
        ch_reads_fusion = reads.join(ch_fusion_list)

        FUSIONINSPECTOR( ch_reads_fusion, ch_starfusion_ref)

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
