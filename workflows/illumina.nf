#!/usr/bin/env nextflow
nextflow.enable.dsl=2


// Read quality check and filtering
include { quality_check as raw_qc; FASTP } from "../modules/quality_assessment.nf"
include { FASTP as POLYG_FASTP } from "../modules/quality_assessment.nf"
include { MULTIQC as FASTP_MULTIQC } from "../modules/quality_assessment.nf" 
include { quality_check as filtered_qc } from "../modules/quality_assessment.nf"
include { quality_check as noblank_qc } from "../modules/quality_assessment.nf"
include { quality_check as nohost_qc } from "../modules/quality_assessment.nf"

// Remove contaminant (invoked only for low_biomass samples; guarded in the workflow body)
include { illumina_remove_contaminants as remove_contaminants } from "../modules/remove_contaminant.nf"

// Remove host
include { remove_host } from "../modules/remove_host.nf"

// Custom genome mapping
include { SHORT_MAP2GENOME  as NODECONTAM_MAP2GENOME } from "../modules/genome_mapping.nf"
include { SHORT_MAP2GENOME  as FILTERED_MAP2GENOME } from "../modules/genome_mapping.nf"
include { SHORT_MAP2GENOME  as DECONTAMED_MAP2GENOME } from "../modules/genome_mapping.nf"


// A function to delete white spaces from an input string and covert it to lower case 
def deleteWS(string){

    return string.replaceAll(/\s+/, '').toLowerCase()

}



// Main workflow
workflow illumina {
   take:
     sample_type
     file_ch


    main:

     // Software Version Capturing - runsheet
     software_versions_ch = channel.empty()

    file_ch.map{
                row -> deleteWS(row.paired) == 'true'  ? tuple( "${row.sample_id}", [file("${row.forward}", checkIfExists: true), file("${row.reverse}", checkIfExists: true)], deleteWS(row.paired)) : 
                                                         tuple( "${row.sample_id}", [file("${row.forward}", checkIfExists: true)], deleteWS(row.paired))
                }.set{reads_ch}



    // Quality check and trim the input reads
    raw_qc_res = raw_qc(channel.of("HRrm"), params.multiqc_config, reads_ch)

    //NODECONTAM_MAP2GENOME(params.custom_genome, channel.of("no_decontam"), reads_ch)
    FASTP(channel.of('false'), reads_ch) // no ployG trimming
    POLYG_FASTP(channel.of('true'), FASTP.out.reads) // polyg trimming
    filtered_ch = POLYG_FASTP.out.reads
    json_ch = POLYG_FASTP.out.json.map{_sample_id, json -> json}.collect()
    //FILTERED_MAP2GENOME(params.custom_genome, channel.of("filtered"), filtered_ch)
    filtered_qc_res = filtered_qc(channel.of("filtered"), params.multiqc_config, filtered_ch)
    FASTP_MULTIQC(channel.of('fastp'), params.multiqc_config, json_ch)

    // Quality check software capturing
    raw_qc_res.versions | mix(software_versions_ch) | set{software_versions_ch}
    //NODECONTAM_MAP2GENOME.out.version | mix(software_versions_ch) | set{software_versions_ch}
    //FILTERED_MAP2GENOME.out.version | mix(software_versions_ch) | set{software_versions_ch}
    filtered_qc_res.versions | mix(software_versions_ch) | set{software_versions_ch}

    // By default filtered reads are reads after quality filtering with fastp
    filtered_reads = filtered_ch
    // Get the number of reads per sample after read filtering
    // relative abundance to count calculation for metaphlan results
    reads_per_sample = filtered_qc_res.reads_per_sample


    if(sample_type == "low_biomass"){

    // Remove contaminants and quality check
    remove_contaminants_res = remove_contaminants(file_ch, filtered_ch)
    noblank_qc_res = noblank_qc(channel.of("decontam"), params.multiqc_config,remove_contaminants_res.clean_reads)
    remove_contaminants_res.versions | mix(software_versions_ch) | set{software_versions_ch}
    noblank_qc_res.versions | mix(software_versions_ch) | set{software_versions_ch}


    // Prepare metadata
    meta_header = channel.of(["sample_id", "group", "NTC", "concentration"])
    file_ch.map{
                row -> tuple( "${row.sample_id}", row.group, deleteWS(row.NTC), row.concentration )
                }
                .distinct()
                .set{body}

    meta_header.concat(body)
              .map{ sample_id, group, NTC, concentration ->
                   "${sample_id},${group},${NTC},${concentration}"
              }
              .collectFile(name: "metadata_file.txt", newLine: true, sort:false)
              .set{metadata}
 
   // If the dataset is a low biomass dataset then the filtered reads
   // are reads after contaminants (negative control) have been removed
    filtered_reads = remove_contaminants_res.clean_reads
   // Get the number of reads per sample after removing contaminants for
   // relative abundance to count calculation for metaphlan results
    reads_per_sample              = noblank_qc_res.reads_per_sample
    remove_contaminants_res_reads = remove_contaminants_res.clean_reads
    remove_contaminants_res_logs  = remove_contaminants_res.logs
    noblank_qc_res_qc             = noblank_qc_res.qc
    noblank_qc_res_multiqc        = noblank_qc_res.multiqc
    zip_noblank_multiqc_ch        = noblank_qc_res.zip_multiqc

   } else{


    // Prepare metadata
    meta_header = channel.of(["sample_id", "group"])
    file_ch.map{
                row -> tuple( "${row.sample_id}", row.group)
                }
                .distinct()
                .set{body}

    meta_header.concat(body)
              .map{ sample_id, group ->
                   "${sample_id},${group}"
              }
              .collectFile(name: "metadata_file.txt", newLine: true, sort:false)
              .set{metadata}

    remove_contaminants_res_reads = channel.empty()
    remove_contaminants_res_logs  = channel.empty()
    noblank_qc_res_qc             = channel.empty()
    noblank_qc_res_multiqc        = channel.empty()
    zip_noblank_multiqc_ch        = channel.empty()
 
   }    


   // if host database or host link or host fats or host name is provided then remove 
   // host sequences
   if( params.host_db_dir || params.host_url || params.host_fasta || params.host_name ){

    // Remove host
    remove_host_res = remove_host("HostRm", params.host_name, params.host_url, params.host_fasta,
                params.host_db_dir, filtered_reads)

    //DECONTAMED_MAP2GENOME(params.custom_genome, channel.of("decontamed"), clean_reads)
    nohost_qc_res = nohost_qc(channel.of("HostRm"), params.multiqc_config, remove_host.out.clean_reads)

    //DECONTAMED_MAP2GENOME.out.version | mix(software_versions_ch) | set{software_versions_ch}
    remove_host_res.versions | mix(software_versions_ch) | set{software_versions_ch}


    clean_reads            = remove_host_res.clean_reads
    host_db_res            = remove_host_res.host_db
    nohost_reads_ch        = remove_host_res.clean_reads
    nohost_qc_res_qc       = nohost_qc_res.qc
    nohost_qc_res_multiqc  = nohost_qc_res.multiqc
    zip_nohost_multiqc_ch  = nohost_qc_res.zip_multiqc
    // Get the number of reads per sample after removing contaminants and host reads for
    // relative abundance to count calculation for metaphlan results
    reads_per_sample       = nohost_qc_res.reads_per_sample
   }else{

    clean_reads            = filtered_reads
    host_db_res            = channel.empty()
    nohost_reads_ch        = channel.empty()
    nohost_qc_res_qc       = channel.empty()
    nohost_qc_res_multiqc  = channel.empty()
    zip_nohost_multiqc_ch  = channel.empty()

   }


    

     emit:
        //-----To be published
        // Raw reads and QC results
        raw_qc               = raw_qc_res.qc // html and zip
        raw_multiqc          = raw_qc_res.multiqc
        zip_raw_multiqc      = raw_qc_res.zip_multiqc
        // Fastp filtered and trimmed reads and QC results
        fastp_reads          = FASTP.out.reads  // first trimm
        fastp_log            = FASTP.out.log
        filtered_reads       = POLYG_FASTP.out.reads // polyG trim
        filtered_log         = POLYG_FASTP.out.log
        filtered_qc          = filtered_qc_res.qc
        filtered_multiqc     = filtered_qc_res.multiqc
        zip_filtered_multiqc = filtered_qc_res.zip_multiqc
        // Contaminant removed reads and QC results
        blank_removed_log    = remove_contaminants_res_logs
        blank_removed_reads  = remove_contaminants_res_reads
        noblank_qc           = noblank_qc_res_qc
        noblank_multiqc      = noblank_qc_res_multiqc
        zip_noblank_multiqc  = zip_noblank_multiqc_ch
        // Host removed reads and QC results
        host_db              = host_db_res
        nohost_reads         = nohost_reads_ch 
        nohost_qc            = nohost_qc_res_qc
        nohost_multiqc       = nohost_qc_res_multiqc
        zip_nohost_multiqc   = zip_nohost_multiqc_ch

        // Not published
        clean_reads          = clean_reads
        reads_per_sample     = reads_per_sample
        metadata             = metadata
        software_versions    = software_versions_ch

}



workflow {


       channel.fromPath(params.input_file, checkIfExists: true)
           .splitCsv(header:true)
           .set{file_ch}

       illumina(params.sample_type, file_ch)


}
