#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/**************************************************************************************** 
***************************  Assembly-based processing workflow *************************
****************************************************************************************/

// Assembly-based workflow
// Processes to create the required database(s) if not provided
include { SETUP_CAT_DB; SETUP_KOFAMSCAN_DB; SETUP_GTDBTK_DB;
          SETUP_CHOCOPHLAN} from "./database_creation.nf"

// short-read specific modules
include { ASSEMBLE } from "./assembly.nf"
include { MAPPING as SHORT_MAPPING} from "./read_mapping.nf"

// Long read specific modules
include { FLYE ; POLISH_ASSEMBLY } from "./assembly.nf"
include { LONG_MAPPING } from "./long_read_mapping.nf"

include {SAM_TO_BAM} from "./read_mapping.nf"

include { RENAME_HEADERS; SUMMARIZE_ASSEMBLIES } from "./assembly.nf"
include { CALL_GENES; REMOVE_LINEWRAPS } from "./assembly_annotation.nf"
include { KO_ANNOTATION; FILTER_KFAMSCAN } from "./assembly_annotation.nf"
include { TAX_CLASSIFICATION } from "./assembly_annotation.nf"
include { GET_COV_AND_DET } from "./coverage.nf"
include { COMBINE_GENE_ANNOTS_TAX_AND_COVERAGE; MAKE_COMBINED_GENE_LEVEL_TABLES } from "./combine_contig_annotation.nf"

// Gene taxonomy
include { ASSEMBLY_TABLE as GT_ASSEMBLY_TABLE; HEATMAP as GT_UNFILTERED_HEATMAP } from "./downstream_analysis.nf"
include { FILTER_RARE as GT_FILTER_RARE; HEATMAP as GT_FILTERED_HEATMAP } from "./downstream_analysis.nf"

// Gene functions/KO
include { ASSEMBLY_TABLE as GF_ASSEMBLY_TABLE; HEATMAP as GF_UNFILTERED_HEATMAP } from "./downstream_analysis.nf"
include { FILTER_RARE as GF_FILTER_RARE; HEATMAP as GF_FILTERED_HEATMAP } from "./downstream_analysis.nf"

// Contig taxonomy
include { COMBINE_CONTIG_TAX_AND_COVERAGE; MAKE_COMBINED_CONTIG_TAX_TABLES } from "./combine_contig_annotation.nf"
include { ASSEMBLY_TABLE as CONTIG_ASSEMBLY_TABLE; HEATMAP as CONTIG_UNFILTERED_HEATMAP } from "./downstream_analysis.nf"
include { FILTER_RARE as CONTIG_FILTER_RARE; HEATMAP as CONTIG_FILTERED_HEATMAP } from "./downstream_analysis.nf"

// Low biomass modules
include { DECONTAM as GT_DECONTAM; HEATMAP as GT_DECONTAM_HEATMAP } from "./downstream_analysis.nf"
include { DECONTAM as GF_DECONTAM; HEATMAP as GF_DECONTAM_HEATMAP } from "./downstream_analysis.nf"
include { DECONTAM as CONTIG_DECONTAM; HEATMAP as CONTIG_DECONTAM_HEATMAP } from "./downstream_analysis.nf"

include { METABAT_BINNING } from "./binning.nf"
include { summarize_bins } from "./summarize_bins.nf"
include { summarize_mags } from "./summarize_MAG.nf"
include { GENERATE_ASSEMBLY_PROCESSING_OVERVIEW_TABLE } from "./summarize_assembly-based_processing.nf"


workflow assembly_based {

    take:
        metadata
        file_ch
        filtered_ch
        ko_db_dir
        cat_db
        gtdbtk_db_dir
        use_gtdbtk_scratch_location

    main:
        /*****************************************************
        ************* Assembly-based analysis ****************
        *****************************************************/

        software_versions_ch = channel.empty()
        // ------------------ Initialize optional outputs
        // Databases
        kofam_db                               = channel.empty()
        cat_db                                 = channel.empty()
        gtdbk_db                               = channel.empty()
		// Gene-level taxonomy tables and heatmaps
        decontam_gene_taxonomy_res_table       = channel.empty()
        decontam_gene_taxonomy_res_result      = channel.empty()
        decontam_gene_taxonomy_res_fail        = channel.empty()
        decontam_gene_taxonomy_res_heatmap     = channel.empty()
        // Gene-level function tables and heatmaps
        decontam_gene_function_res_table       = channel.empty()
        decontam_gene_function_res_result      = channel.empty()
        decontam_gene_function_res_fail        = channel.empty()
        decontam_gene_function_res_heatmap     = channel.empty()
        // Contig-level taxonomy tables and heatmaps
        decontam_contig_taxonomy_res_table     = channel.empty()
        decontam_contig_taxonomy_res_result    = channel.empty()
        decontam_contig_taxonomy_res_fail      = channel.empty()
        decontam_contig_taxonomy_res_heatmap   = channel.empty()
        

        if(params.technology == "illumina"){
            // Assemble reads to contigs
            ASSEMBLE(filtered_ch)
            // Rename assembly header
            ASSEMBLE.out.contigs | RENAME_HEADERS
            ASSEMBLE.out.version | mix(software_versions_ch) | set{software_versions_ch}
        }else{
            // Assemble reads to contigs
            FLYE(filtered_ch)          
            // Polish assembly then rename assembly header
            raw_assembly_ch = FLYE.out.contigs
            POLISH_ASSEMBLY(raw_assembly_ch.join(filtered_ch))
            POLISH_ASSEMBLY.out.contigs | RENAME_HEADERS
            FLYE.out.version | mix(software_versions_ch) | set{software_versions_ch}
            POLISH_ASSEMBLY.out.version | mix(software_versions_ch) | set{software_versions_ch}
        }

        assembly_log = params.technology == "illumina" ? ASSEMBLE.out.log : POLISH_ASSEMBLY.out.log

        assembly_ch = RENAME_HEADERS.out.contigs
        assemblies_ch = assembly_ch.map{
                                      _sample_id, assembly -> file("${assembly}")
                                      }.collect()
        SUMMARIZE_ASSEMBLIES(assemblies_ch)

        // Write failed assemblies to a Failed assemblies file
        failed_assemblies = RENAME_HEADERS.out.failed_assembly
        
        failed_assemblies
              .map{ fail_file -> fail_file.text }
              .collectFile(name: "Failed-assemblies.tsv", cache: false)
              .set{failed_assemblies_file}
        
 
        // Map reads to assembly
        if(params.technology == "illumina"){
            SHORT_MAPPING(assembly_ch.join(filtered_ch))
            SHORT_MAPPING.out.sam | SAM_TO_BAM
            SHORT_MAPPING.out.version | mix(software_versions_ch) | set{software_versions_ch}
            read_mapping_ch = SAM_TO_BAM.out.bam
            sam_ch = SHORT_MAPPING.out.sam
        }else{
            LONG_MAPPING(assembly_ch.join(filtered_ch))
            LONG_MAPPING.out.sam | SAM_TO_BAM
            LONG_MAPPING.out.version | mix(software_versions_ch) | set{software_versions_ch}
            read_mapping_ch = SAM_TO_BAM.out.bam
            sam_ch = LONG_MAPPING.out.sam
        }

        mapping_info_ch = sam_ch.map{ _sample_id, _sam, mapping_info -> mapping_info }
        // Annotate assembly
        CALL_GENES(assembly_ch)
        CALL_GENES.out.genes | REMOVE_LINEWRAPS

        gff_ch   =   CALL_GENES.out.genes.map{_sample_id, _aa, _nt, gff -> gff}
        genes_ch = REMOVE_LINEWRAPS.out.genes

        if (ko_db_dir){

            KO_ANNOTATION(assembly_ch.join(genes_ch), ko_db_dir)
            KO_ANNOTATION.out.temp_table | FILTER_KFAMSCAN
            annotations_ch = FILTER_KFAMSCAN.out.ko_annotation

        }else{

            kofamscan_setup_res = SETUP_KOFAMSCAN_DB()
            kofam_db = kofamscan_setup_res.ko_db_dir
            kofamscan_setup_res.version | mix(software_versions_ch) | set{software_versions_ch}
            KO_ANNOTATION(assembly_ch.join(genes_ch), kofam_db)
            KO_ANNOTATION.out.temp_table | FILTER_KFAMSCAN
            annotations_ch = FILTER_KFAMSCAN.out.ko_annotation

        }

        if (cat_db){         

            TAX_CLASSIFICATION(assembly_ch.join(genes_ch), cat_db)
            taxonomy_ch = TAX_CLASSIFICATION.out.taxonomy

        }else{

            cat_setup_res = SETUP_CAT_DB(params.CAT_DB_LINK)
            cat_db = cat_setup_res.cat_db
            cat_setup_res.version | mix(software_versions_ch) | set{software_versions_ch}
            TAX_CLASSIFICATION(assembly_ch.join(genes_ch), cat_db)
            taxonomy_ch = TAX_CLASSIFICATION.out.taxonomy
        }

        // Calculate gene coverage and depth
        GET_COV_AND_DET(read_mapping_ch
                           .join(assembly_ch)
                           .join(genes_ch))
        coverage_ch = GET_COV_AND_DET.out.coverages

        // Combine contig annotations
        tax_and_cov_ch = COMBINE_GENE_ANNOTS_TAX_AND_COVERAGE(coverage_ch
                                                                .join(annotations_ch)
                                                                .join(taxonomy_ch)
                                                                .join(genes_ch)
                                                                .join(assembly_ch))
                                                                
        gene_coverage_annotation_and_tax_files_ch = tax_and_cov_ch.map{
                                                         _sample_id, coverage -> file("${coverage}")
                                                         }.collect()

        // Gene level
        MAKE_COMBINED_GENE_LEVEL_TABLES(gene_coverage_annotation_and_tax_files_ch)

        // ------------------ Gene taxonomy
        // Unfiltered
        gene_taxonomy_ch = channel.of(['taxonomy', 'Gene'])
        GT_ASSEMBLY_TABLE(gene_taxonomy_ch, MAKE_COMBINED_GENE_LEVEL_TABLES.out.norm_taxonomy_coverages, 
                          SUMMARIZE_ASSEMBLIES.out.summary)
        unfilt_gene_taxonomy_heatmap_meta = channel.of([group: "group", samples: 'sample_id',
                                               prefix:  'Combined-gene-level-taxonomy_unfiltered']) 
        GT_UNFILTERED_HEATMAP(unfilt_gene_taxonomy_heatmap_meta, GT_ASSEMBLY_TABLE.out.table, metadata)
        // Filtered - filter out species less than 1000 CPM across samples
        filt_gene_taxonomy_meta = channel.of([mode: 'values_sum', filter_threshold : 1000,
                            output_file: "Combined-gene-level-taxonomy_filtered${params.assay_suffix}.tsv"])
        GT_FILTER_RARE(filt_gene_taxonomy_meta, GT_ASSEMBLY_TABLE.out.table)
        filt_gene_taxonomy_heatmap_meta = channel.of([group: "group", samples: 'sample_id',
                                             prefix:  'Combined-gene-level-taxonomy_filtered'])
        GT_FILTERED_HEATMAP(filt_gene_taxonomy_heatmap_meta, GT_FILTER_RARE.out.table, metadata)

       // ---------------------- Gene functions
       gene_function_ch = channel.of(['KO', 'Gene'])
       // Unfiltered
       GF_ASSEMBLY_TABLE(gene_function_ch, MAKE_COMBINED_GENE_LEVEL_TABLES.out.norm_function_coverages,
                         SUMMARIZE_ASSEMBLIES.out.summary)
       unfilt_gene_function_heatmap_meta = channel.of([group: "group", samples: 'sample_id',
                                        prefix:  'Combined-gene-level-KO-function_unfiltered'])
       GF_UNFILTERED_HEATMAP(unfilt_gene_function_heatmap_meta, GF_ASSEMBLY_TABLE.out.table, metadata)

       // Filtered - filter out KO_ID less than 1000 CPM across samples
       filt_gene_function_meta = channel.of([mode: 'values_sum', filter_threshold : 1000,
                            output_file: "Combined-gene-level-KO-function_filtered${params.assay_suffix}.tsv"])
       GF_FILTER_RARE(filt_gene_function_meta, GF_ASSEMBLY_TABLE.out.table)
       filt_gene_function_heatmap_meta = channel.of([group: "group", samples: 'sample_id',
                                             prefix:  'Combined-gene-level-KO-function_filtered'])
       GF_FILTERED_HEATMAP(filt_gene_function_heatmap_meta, GF_FILTER_RARE.out.table, metadata)
   
        combined_cov_ch = COMBINE_CONTIG_TAX_AND_COVERAGE(coverage_ch
                                                            .join(taxonomy_ch)
                                                            .join(genes_ch)
                                                            .join(assembly_ch))

        // ------------------------ Contig taxonomy
        MAKE_COMBINED_CONTIG_TAX_TABLES(combined_cov_ch.map{
                                               _sample_id, coverage -> file("${coverage}")
                                               }.collect())

       // Unfiltered
       contig_ch = channel.of(['taxonomy', 'Contig'])
       CONTIG_ASSEMBLY_TABLE(contig_ch, MAKE_COMBINED_CONTIG_TAX_TABLES.out.norm_taxonomy, SUMMARIZE_ASSEMBLIES.out.summary)
       unfilt_contig_heatmap_meta = channel.of([group: "group", samples: 'sample_id', 
                                        prefix:  'Combined-contig-level-taxonomy_unfiltered'])
       CONTIG_UNFILTERED_HEATMAP(unfilt_contig_heatmap_meta, CONTIG_ASSEMBLY_TABLE.out.table, metadata)
       // Filtered - filter at 1000 CPM
       filt_contig_meta = channel.of([mode: 'values_sum', filter_threshold : 1000, 
                            output_file: "Combined-contig-level-taxonomy_filtered${params.assay_suffix}.tsv"])
       CONTIG_FILTER_RARE(filt_contig_meta, CONTIG_ASSEMBLY_TABLE.out.table)
       filt_contig_heatmap_meta = channel.of([group: "group", samples: 'sample_id',
                                             prefix:  'Combined-contig-level-taxonomy_filtered'])
       CONTIG_FILTERED_HEATMAP(filt_contig_heatmap_meta, CONTIG_FILTER_RARE.out.table, metadata)

        // Assembly binning
        METABAT_BINNING(assembly_ch.join(read_mapping_ch))
        binning_ch = METABAT_BINNING.out.bins
        binning_ch | summarize_bins
        depth_ch = METABAT_BINNING.out.depth
        metabat_assembly_depth_files_ch = depth_ch.map{
                                           _sample_id, depth -> file("${depth}")
                                           }.collect()
        bins_ch = binning_ch.map{
                         _sample_id, bins -> bins instanceof List ? bins.each{bin -> file("${bin}")}: bins 
                         }.flatten().collect()
   
         
        // Check Bins and Summarize MAGs
        if(gtdbtk_db_dir){
            summarize_mags(summarize_bins.out.bins_checkm_results,
                      bins_ch,
                      gtdbtk_db_dir, use_gtdbtk_scratch_location,
                      gene_coverage_annotation_and_tax_files_ch)
        }else{

            gtdbtk_setup_res = SETUP_GTDBTK_DB(params.GTDBTK_LINK)
            gtdbk_db = gtdbtk_setup_res.gtdbtk_db_dir
            gtdbtk_setup_res.version | mix(software_versions_ch) | set{software_versions_ch}
            summarize_mags(summarize_bins.out.bins_checkm_results,
                      bins_ch, gtdbk_db, 
                      use_gtdbtk_scratch_location,
                      gene_coverage_annotation_and_tax_files_ch)          
        }

        // Get the predicted amino acids for all the samples
        genes_aa_ch = genes_ch.map{_sample_id, aa, _nt -> file("${aa}")}.collect() 
    
        // Generating a file with sample ids on a new line
        file_ch.map{row -> "${row.sample_id}"}
              .unique()
              .collectFile(name: "${launchDir}/unique-sample-IDs.txt", newLine: true)
              .set{sample_ids_ch}


        bam_files = read_mapping_ch.map{_sample_id, bam -> file("${bam}")}.collect()
        // Summarize Assembly-based analysis
        assembly_processing_overview_table = GENERATE_ASSEMBLY_PROCESSING_OVERVIEW_TABLE(sample_ids_ch,
                                                    summarize_mags.out.MAGs_dir, 
                                                    assemblies_ch,
                                                    genes_aa_ch,
                                                    metabat_assembly_depth_files_ch,
                                                    bins_ch,
                                                    bam_files)

       // Decontaminated - using decontam threshold of 0.5 since it was more likely to detect contaminants than 0.1.
        if(params.sample_type == "low_biomass"){ 

            // Gene taxonomy
            decontam_gene_taxonomy_meta = channel.of([feature: 'species', samples: 'sample_id',
                                    prevalence: 'NTC', frequency: 'concentration',
                                    decontam_threshold: params.decontam_threshold, method: 'gene-taxonomy',
                                    ntc_name: 'true'])

            GT_DECONTAM(decontam_gene_taxonomy_meta, metadata, GT_FILTER_RARE.out.table)
            decontam_gene_taxonomy_res_table  = GT_DECONTAM.out.table
            decontam_gene_taxonomy_res_result = GT_DECONTAM.out.result
            decontam_gene_taxonomy_res_fail   = GT_DECONTAM.out.failure          
            decontam_gene_taxonomy_heatmap_meta = channel.of([group: "group", samples: 'sample_id',
                                                    prefix:  'Combined-gene-level-taxonomy_decontam'])        
            GT_DECONTAM_HEATMAP(decontam_gene_taxonomy_heatmap_meta, GT_DECONTAM.out.table, metadata)
            decontam_gene_taxonomy_res_heatmap = GT_DECONTAM_HEATMAP.out.plot



            // Gene functions (KO)
        decontam_gene_function_meta = channel.of([feature: 'KO_ID', samples: 'sample_id',
                                    prevalence: 'NTC', frequency: 'concentration',
                                    decontam_threshold: params.decontam_threshold, method: 'gene-function',
                                    ntc_name: 'true']) 
            GF_DECONTAM(decontam_gene_function_meta, metadata, GF_FILTER_RARE.out.table)
            decontam_gene_function_res_table  = GF_DECONTAM.out.table
            decontam_gene_function_res_result = GF_DECONTAM.out.result
            decontam_gene_function_res_fail   = GF_DECONTAM.out.failure
            decontam_gene_function_heatmap_meta = channel.of([group: "group", samples: 'sample_id',
                                                    prefix:  'Combined-gene-level-KO-function_decontam'])
            GF_DECONTAM_HEATMAP(decontam_gene_function_heatmap_meta, GF_DECONTAM.out.table, metadata)
            decontam_gene_function_res_heatmap = GF_DECONTAM_HEATMAP.out.plot

        
        // Contig
        decontam_contig_meta = channel.of([feature: 'species', samples: 'sample_id',
                                    prevalence: 'NTC', frequency: 'concentration',
                                    decontam_threshold: params.decontam_threshold, method: 'contig-taxonomy', 
                                    ntc_name: 'true'])
        CONTIG_DECONTAM(decontam_contig_meta, metadata, CONTIG_FILTER_RARE.out.table)
        decontam_contig_taxonomy_res_table  = CONTIG_DECONTAM.out.table
        decontam_contig_taxonomy_res_result = CONTIG_DECONTAM.out.result
        decontam_contig_taxonomy_res_fail   = CONTIG_DECONTAM.out.failure
        decontam_contig_heatmap_meta = channel.of([group: "group", samples: 'sample_id', 
                                                    prefix:  'Combined-contig-level-taxonomy_decontam'])
        CONTIG_DECONTAM_HEATMAP(decontam_contig_heatmap_meta, CONTIG_DECONTAM.out.table, metadata)
        decontam_contig_taxonomy_res_heatmap = CONTIG_DECONTAM_HEATMAP.out.plot


    
            // Capture software versions
            CONTIG_DECONTAM.out.version | mix(software_versions_ch) | set{software_versions_ch}
            CONTIG_DECONTAM_HEATMAP.out.version | mix(software_versions_ch) | set{software_versions_ch} 
 
        }

        RENAME_HEADERS.out.version | mix(software_versions_ch) | set{software_versions_ch}
        SUMMARIZE_ASSEMBLIES.out.version | mix(software_versions_ch) | set{software_versions_ch}
        SAM_TO_BAM.out.version | mix(software_versions_ch) | set{software_versions_ch}
        CALL_GENES.out.version | mix(software_versions_ch) | set{software_versions_ch}
        REMOVE_LINEWRAPS.out.version | mix(software_versions_ch) | set{software_versions_ch}
        KO_ANNOTATION.out.version | mix(software_versions_ch) | set{software_versions_ch}
        FILTER_KFAMSCAN.out.version | mix(software_versions_ch) | set{software_versions_ch}
        TAX_CLASSIFICATION.out.version | mix(software_versions_ch) | set{software_versions_ch}
        GET_COV_AND_DET.out.version | mix(software_versions_ch) | set{software_versions_ch}
        MAKE_COMBINED_GENE_LEVEL_TABLES.out.version | mix(software_versions_ch) | set{software_versions_ch}
        MAKE_COMBINED_CONTIG_TAX_TABLES.out.version | mix(software_versions_ch) | set{software_versions_ch}
        METABAT_BINNING.out.version | mix(software_versions_ch) | set{software_versions_ch}
        summarize_bins.out.versions | mix(software_versions_ch) | set{software_versions_ch}
        summarize_mags.out.versions | mix(software_versions_ch) | set{software_versions_ch}


    emit:
        //databases
        kofam_db                           = kofam_db
        cat_db                             = cat_db
        gtdbk_db                           = gtdbk_db

        assembly                           = RENAME_HEADERS.out.contigs
        assembly_log                       = assembly_log
        assembly_summary                   = SUMMARIZE_ASSEMBLIES.out.summary
        
        mapping_info                       = mapping_info_ch
        bam                                = SAM_TO_BAM.out.bam
        genes_gff                          = gff_ch 
        genes_aa_and_nt                    = genes_ch // amino acid and nucleotide sequences
        annotation                         = FILTER_KFAMSCAN.out.ko_annotation
        taxonomy                           = TAX_CLASSIFICATION.out.taxonomy
        gene_tax_and_cov                   = tax_and_cov_ch
        contig_tax_and_cov                 = combined_cov_ch
        coverage                           = GET_COV_AND_DET.out.coverages
        // Gene-level taxonomy tables and heatmaps
        raw_gene_taxonomy                  = MAKE_COMBINED_GENE_LEVEL_TABLES.out.raw_taxonomy_coverages
        norm_gene_taxonomy                 = MAKE_COMBINED_GENE_LEVEL_TABLES.out.norm_taxonomy_coverages
        unfiltered_gene_taxonomy_table     = GT_ASSEMBLY_TABLE.out.table
        unfiltered_gene_taxonomy_heatmap   = GT_UNFILTERED_HEATMAP.out.plot
        filtered_gene_taxonomy_table       = GT_FILTER_RARE.out.table
        filtered_gene_taxonomy_heatmap     = GT_FILTERED_HEATMAP.out.plot
        decontam_gene_taxonomy_table       = decontam_gene_taxonomy_res_table
        decontam_gene_taxonomy_result      = decontam_gene_taxonomy_res_result
        decontam_gene_taxonomy_fail        = decontam_gene_taxonomy_res_fail
        decontam_gene_taxonomy_heatmap     = decontam_gene_taxonomy_res_heatmap
        // Gene-level function tables and heatmaps
        raw_gene_function                  = MAKE_COMBINED_GENE_LEVEL_TABLES.out.raw_function_coverages
        norm_gene_function                 = MAKE_COMBINED_GENE_LEVEL_TABLES.out.norm_function_coverages
        unfiltered_gene_function_table     = GF_ASSEMBLY_TABLE.out.table
        unfiltered_gene_function_heatmap   = GF_UNFILTERED_HEATMAP.out.plot
        filtered_gene_function_table       = GF_FILTER_RARE.out.table
        filtered_gene_function_heatmap     = GF_FILTERED_HEATMAP.out.plot 
        decontam_gene_function_table       = decontam_gene_function_res_table
        decontam_gene_function_result      = decontam_gene_function_res_result
        decontam_gene_function_fail        = decontam_gene_function_res_fail
        decontam_gene_function_heatmap     = decontam_gene_function_res_heatmap
        // Contig-level taxonomy tables and heatmaps
        raw_contig_taxonomy                = MAKE_COMBINED_CONTIG_TAX_TABLES.out.raw_taxonomy
        norm_contig_taxonomy               = MAKE_COMBINED_CONTIG_TAX_TABLES.out.norm_taxonomy
        unfiltered_contig_taxonomy_table   = CONTIG_ASSEMBLY_TABLE.out.table
        unfiltered_contig_taxonomy_heatmap = CONTIG_UNFILTERED_HEATMAP.out.plot
        filtered_contig_taxonomy_table     = CONTIG_FILTER_RARE.out.table
        filtered_contig_taxonomy_heatmap   = CONTIG_FILTERED_HEATMAP.out.plot 
        decontam_contig_taxonomy_table     = decontam_contig_taxonomy_res_table
        decontam_contig_taxonomy_result    = decontam_contig_taxonomy_res_result
        decontam_contig_taxonomy_fail      = decontam_contig_taxonomy_res_fail
        decontam_contig_taxonomy_heatmap   = decontam_contig_taxonomy_res_heatmap

        assembly_depth                     =  METABAT_BINNING.out.depth
        // Binning results and summaries
        bins                               = summarize_bins.out.bins // zipped bins
        bins_summary                       = summarize_bins.out.bin_summaries
        bins_checkm_results                = summarize_bins.out.bins_checkm_results
        bins_overview_table                = summarize_bins.out.overview_table
        // MAG-level summaries and annotations
        mags                               = summarize_mags.out.MAGs // zipped MAGs
        mags_summary                       = summarize_mags.out.MAG_summaries
        mags_overview_table                = summarize_mags.out.MAGs_overview
        mags_level_KO_annotations          = summarize_mags.out.MAG_level_KO_annotations
        mags_KO_annots_with_KEGG_decoder   = summarize_mags.out.MAG_KO_annots_with_KEGG_decoder

        assembly_processing_overview_table = assembly_processing_overview_table
        versions                           = software_versions_ch
        failed_assemblies                  = failed_assemblies_file

}
