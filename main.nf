#!/usr/bin/env nextflow

params.help = false

/**************************************************
* HELP MENU  **************************************
**************************************************/
def printHelp() {
  println()
  println("Nextflow Metagenomics Consensus Workflow: $workflow.manifest.version")
  println("USAGE:")
  println("Example 1: Illumina Standard Sample.")
  println("   > nextflow run main.nf -resume -profile slurm,singularity --technology illumina --sample_type standard --input_file PE_samples.csv  --errorStrategy 'ignore'")
  println()
  println("Example 2: Nanopore Standard Sample. Start with pod5 files as input, and run the pipeline on slurm in conda environments.")
  println("   > nextflow run main.nf -resume -profile slurm,mamba --technology nanopore --sample_type standard --input_file input_dir_barcodes.csv --input_type 'directory' --kit_name 'SQK-RPB114-24' --input_dir /path/to/pod5/directory/ --errorStrategy 'ignore' ")
  println()
  println("Example 3: Illumina Low-Biomass Sample.")
  println("   > nextflow run main.nf -resume -profile slurm,singularity --technology illumina --sample_type low_biomass --input_file PE_samples.csv  --errorStrategy 'ignore' ")
  println()
  println("Example 4: : Nanopore Low-Biomass Sample. Start with multiple FASTQ files per sample as input, and run the pipeline on slurm in singularity environments.")
  println("   > nextflow run main.nf -resume -profile slurm,singularity --technology nanopore --sample_type low_biomass --input_file multiple.csv --input_type 'multiple' --errorStrategy 'ignore' ")
  println()
  println("Example 5: Run jobs locally in conda environments, supply a GLDS accession, and specify the path to an existing conda environment.")
  println("   > nextflow run main.nf -resume -profile mamba --technology illumina --sample_type standard --accession OSD-574 --conda_megahit <path/to/existing/conda/environment>")
  println()
  println("Required arguments:")
  println("""-profile [STRING] Specifies the profile to be used to run the workflow. Options are [slurm, singularity, docker, mamba, and  conda].
	                    singularity, docker and conda will run the pipeline locally using singularity, docker, and conda, respectively.
                      To combine profiles, separate two or more profiles with comma. For example, to combine slurm and singularity profiles, pass 'slurm,singularity' as argument. """)		
  println("  --technology [STRING]  Sequencing technology. Options are 'illumina' or 'nanopore'. Default: null.")
  println("  --sample_type [STRING] Sample type. Options are 'standard' or 'low_biomass'. Default: null.")
  println("""  --input_type [STRING] Type of input provided when -technology is 'nanopore'. Options are 'single', 'multiple', or 'directory'. Default: null.
                      'single' means one fastq file per sample will be provided. See --input_file parameter for more details.    
                      'directory' means a directory containing pod5 files to be demultiplexed will be provided. See --input_dir parameter for more details.
                      'multiple' means multiple files per sample will be provided. See --input_file parameter for more details.""")
  println("  --input_dir [PATH] Path to directory containing pod5 files to demultiplex. Required only if -technology is 'nanopore' and -input_type is 'directory'. Default: null.")
  println("  --kit_name [STRING] Name of the nanopore sequencing kit used, which will determine the expected barcode sequences for demultiplexing. Required only if -technology is 'nanopore' and -input_type is 'directory'. Default: null. Example: 'SQK-RPB114-24'.")
  println(" --input_file  [PATH] A 6-column to 8-column csv input file ( Columns: sample_id, [barcode_id], forward, [reverse,], group, NTC, concentration, paired). Required only if a GLDS accession is not provided. Default : null")
  println("""   Please see the files: PE.csv, SE.csv, single.csv, multiple.csv and input_dir_barcodes.csv for examples of Paired end illumina, single-end illumina, single fastq per sample nanopore, 
            multiple fastqs per sample nanopore, and pod5 directory input csv files, respectively. 
            The required columns are sample_id, forward, group, paired, and reverse if paired-end reads are being used.
            The other columns are optional depending on --sample_type..""")
  println("   The sample_id column should contain unique sample ids.")
  println("   The forward and reverse columns should contain the absolute or relative path to the sample's forward and reverse reads.")
  println("   The paired column should be true for paired-end or false for single-end reads.")
  println("   The group column should contain the group that each sample belongs to.")
  println("   The NTC column should contain true for negative control samples and false for non-negative control samples. This is required if --sample_type is 'low_biomass'.") 
  println("   The concentration column should contain the concentration of DNA in each sample. This is required if --sample_type is 'low_biomass'.")
  println()
  println("Optional arguments:")  
  println("  --help  Print this help message and exit")
  println("  --workflow [STRING] Specifies that workflow to be run. Options are one of [read-based, assembly-based, both]. Default: both.")
  println("  --publishDir_mode [STRING]  Specifies how nextflow handles output file publishing. Options can be found here https://www.nextflow.io/docs/latest/process.html#publishdir Default: link.")
  println("  --errorStrategy [STRING] Specifies how nextflow handles errors. Options can be found here https://www.nextflow.io/docs/latest/process.html#errorstrategy. Default: ignore")
  println("  --multiqc_config [PATH] Path to a custom multiqc config file. Default: config/multiqc.config.")
  println("  --use_gtdbtk_scratch_location [BOOLEAN] Should a scratch location be used to store GTDBTK temp files? true or false.")
  println("    Scratch directory for gtdb-tk, if wanting to use disk space instead of RAM, can be memory intensive;")
  println("    see https://ecogenomics.github.io/GTDBTk/faq.html#gtdb-tk-reaches-the-memory-limit-pplacer-crashes")
  println("    leave empty if wanting to use memory, the default, put in quotes the path to a directory that")
  println("    already exists if wanting to use disk space. Default: false.")
  println()
  println("MAG parameters: MAG filtering cutoffs based on checkm quality assessments (in percent); see https://github.com/Ecogenomics/CheckM/wiki/Reported-Statistics.")
  println("	 --min_est_comp [INT] Minimum estimated completion. Default: 90.") 
  println("	 --max_est_redund [INT] Maximum estimated redundancy. Default: 10.") 
  println("	 --max_est_strain_het [INT] Maximum estimated strain heterogeneity. Default: 50.")
  println("	 --reduced_tree [STRING] reduced_tree option for checkm, limits the RAM usage to 16GB; https://github.com/Ecogenomics/CheckM/wiki/Genome-Quality-Commands#tree.")
  println("    'True' for yes, anything else will be considered 'False' and the default full tree will be used. Default: 'True'. ")
  println("	 --max_mem [INT] Maximum memory allowed, passed to megahit assembler. Can be set either by proportion of available on system, e.g. 0.5")
  println("    or by absolute value in bytes, e.g. 100e9 would be 100 GB. Default: 100e9.")
  println()
  println("	 --pileup_mem [STRING] pileup.sh parameter for calculating contig coverage and depth. Memory used by bbmap's pileup.sh (within the GET_COV_AND_DET process). ")
  println("	   passed as the -Xmx parameter, 20g means 20 gigs of RAM, 20m means 20 megabytes.")
  println("	   5g should be sufficient for most assemblies, but if that rule is failing, this may need to be increased.Default: '5g' .")
  println("	 --block_size [int] Block size variable for CAT/diamond, lower value means less RAM usage; see https://github.com/bbuchfink/diamond/wiki/3.-Command-line-options#memory--performance-options. Default: 4.")
  println()
  println("Output directories:")
  println("      --merged_dir [PATH] Specifies where the raw/merged reads will be published. Default: ../Merged_Sequence_Data/.")
  println("      --filtered_reads_dir [PATH] Specifies where filtered reads will be published.  Default: ../Filtered_Sequence_Data/.")
  println("      --trimmed_dir [PATH] Specifies where trimmed reads will be published. Default: ../Trimmed_Sequence_Data/.")
  println("      --human_removed_dir [PATH] Specifies where human-removed reads will be published. Default: ../HR-removed_Sequence_Data/.")
  println("      --decontaminated_dir [PATH] Specifies where decontaminated reads will be published.  Default: ../Decontaminated_Sequence_Data/.")
  println("      --host_removed_dir [PATH] Specifies where host-removed reads will be published.  Default: ../HostRM-removed_Sequence_Data/.")
  println("      --read_based_dir [PATH] Read-based analysis outputs directory.  Default: ../Read-based_Processing/.")
  println("      --assembly_based_dir [PATH] Specifies where the results of assembly-based analysis will be published. Default: ../Assembly-based_Processing/.")  
  println("      --genelab_dir [PATH] Specifies where Genelab outputs will be published.  Default: ../GeneLab/.")
  println("      --logs_dir [PATH] Specifies where tool log outputs will be published.  Default: ../Logs/.")
  println("      --metadata_dir [PATH] Specifies where metadata outputs (e.g software versions) will be published.  Default: ../Metadata/.")
  println()
  println("Genelab specific arguments:")
  println("      --accession [STRING]  A Genelab accession number if the --input_file parameter is not set. If this parameter is set, it will ignore the --input_file parameter. Default: null.")
  println("      --RawFilePattern [STRING]  If we do not want to download all files (which we often won't), we can specify a pattern here to subset the total files.")
  println("                                 For example, if we know we want to download just the fastq.gz files, we can say 'fastq.gz'. We can also provide multiple patterns")
  println("                                 as a comma-separated list. For example, If we want to download the fastq.gz files that also have 'NxtaFlex', 'metagenomics', and 'raw' in") 
  println("                                 their filenames, we can provide '-p fastq.gz,NxtaFlex,metagenomics,raw'. Default: null.")
  println("      --assay_suffix [STRING]  Genelab's assay suffix. Default: _GLmetagenomics.")
  println("      --additional_filename_prefix [STRING] additional prefix to add to output files that describe more than one sample (to make them unique compared to other datasets).")
  println("      include separator at end if adding one, e.g. Swift1S_ if wanted. Default: empty string .")
  println()
  println("""Host removal parameters: Host removal can be performed by either downloading a prebuilt kraken2 database for the host organism,
            downloading a prebuilt human kraken2 database, or building a custom kraken2 database using supplied sequence(s).""")
  println("     --host_name [STRING]  Name of the host organism.  The is the name of the NCBI library to be downloaded. Example, 'human' to download the human database/library. Default: null")
  println("     --host_url [URL] Kraken2 host database online download link. Download tar.gz file of database from the supplied url. Prebuilt kraken databases can be found here https://benlangmead.github.io/aws-indexes/k2. Example, https://zenodo.org/records/8339700/files/k2_Human_20230629.tar.gz?download=1. Default: null")
  println("     --host_fasta [PATH] Build a custom database using the supplied sequence(s)  /path/to/host_sequences.fasta. Default: null.") 
  println("Paths to existing databases and database links.")
  println("        --DB_ROOT [PATH]   FULL PATH to root directory where the databases will be downloaded if they don't exist.") 
  println("                  Relative paths such as '~/' and '../' will fail, please don't use them. Default: ../Reference_DBs/ ")
  println("CAT database directory strings:")
  println("    The strings below will be added to the end of the --database.cat_db path argument provided below.")
  println("         --cat_taxonomy_dir [PATH] CAT taxonomy database directory. Default: 2021-01-07_taxonomy/.")
  println("         --cat_db_sub_dir [PATH] CAT database sub directory. Default: 2021-01-07_CAT_database/.")
  println("         --CAT_DB_LINK [URL] CAT database online download link. Default: https://tbb.bio.uu.nl/bastiaan/CAT_prepare/CAT_prepare_20210107.tar.gz.")
  println("CAT database ")
  println("         --cat_db [PATH] Path to CAT database. Example, /path/to/Reference_DBs/CAT_prepare_20210107/. Default: null.")
  println("Kraken databases: ")
  println("         --host_db_dir  [PATH] Path to a kraken2 database of the host organism. Example, /path/to/Reference_DBs/kraken2-host-db/. Default: null.")
  println("         --human_db_url [URL] Human kraken2 database online download link. Default: https://zenodo.org/records/8339732/files/k2_HPRC_20230810.tar.gz?download=1")
  println("         --human_db_dir [PATH] Path to kraken2 human database for removing human reads. Example. /path/to/Reference_DBs/kraken2-human-db/. Default: null.")
  println("         --krakendb_url [URL] Kraken2 database for read classification online download link.    Default: https://genome-idx.s3.amazonaws.com/kraken/k2_pluspfp_20260226.tar.gz")
  println("         --krakendb_dir [PATH] Path to Kraken2 database for read classification.  Example, /path/to/Reference_DBs/kraken2_pluspfp_20250714/. Default: null.")
  println("Kaiju databases: ")
  println("      --kaijudb_dir [PATH] Path to Kaiju database. Example, /path/to/Reference_DBs/kaiju_nr_euk_20250422/. Default: null.")
  println("      --kaijudb_name [STRING] Name of the Kaiju database to download. Options are nr, nr_euk, refseq, refseq_nr, refseq_ref, progenomes, fungi, viruses, plasmids, and rvdb.  Default: nr_euk")
  println("Humann database:")
  println("      --metaphlan_index [STRING] Metaphlan bowtie2 database index name from here: http://cmprod1.cibio.unitn.it/biobakery4/metaphlan_databases/bowtie2_indexes/. Default: mpa_vJun23_CHOCOPhlAnSGB_202307.")
  println("      --metaphlan_db_dir [PATH] Path to metaphlan database. Example, /path/to/Reference_DBs/metaphlan4-db/. Default: null.")
  println("      --chocophlan_dir [PATH] Path to Humann's chocophlan nucleotide database. Example, /path/to/Reference_DBs/humann3-db/chocophlan/. Default: null.")
  println("      --uniref_dir [PATH] Path to Humann's Uniref protein database. Example, /path/to/Reference_DBs/humann3-db/uniref/. Default: null.")
  println("      --utilities_dir [PATH] Path to Humann's utilities database. Example, /path/to/Reference_DBs/humann3-db/utility_mapping/.  Default: null.")
  println("GTDBTK database:")
  println("      --GTDBTK_LINK [URL] GTDBTK database online download link. Default: https://data.gtdb.ecogenomic.org/releases/release220/220.0/auxillary_files/gtdbtk_package/full_package/gtdbtk_r220_data.tar.gz.")
  println("      --gtdbtk_db_dir  [PATH] Path to GTDBTK database. Example, /path/Reference_DBs/GTDB-tk-ref-db/. Default: null.")
  println("kofam scan database:")
  println("      --ko_db_dir  [PATH] Path to kofam scan database. Example, /path/to/Reference_DBs/kofamscan_db/. Default: null.")
  println("Custom genome database:")
  println("      --custom_genome [PATH] Path to custom genome database for custom genome mapping. Example, /path/to/Reference_DBs/custom_genome_db/. Default: null.")
  println()
  println("Paths to existing conda environments to use, otherwise, new ones will be created using the yaml files in envs/.")
  println("      --conda_bbmap [PATH] Path to a conda environment with bbmap installed. Default: null.")
  println("      --conda_bit [PATH] Path to a conda environment with bit installed. Default: null.")
  println("      --conda_bowtie2 [PATH] Path to a conda environment containing bowtie2. Default: null.") 
  println("      --conda_cat  [PATH] Path to a conda environment containing CAT (Contig annotation tool). Default: null.")
  println("      --conda_checkm [PATH] Path to a conda environment with checkm installed. Default: null.")
  println("      --conda_dorado [PATH] Path to a conda environment with dorado installed. Default: null.")
  println("      --conda_fastp [PATH] Path to a conda environment containing fastp. Default: null.")
  println("      --conda_fastqc [PATH] Path to a conda environment with fastqc installed. Default: null.")
  println("      --conda_filtlong [PATH] Path to a conda environment containing filtlong. Default: null.")
  println("      --conda_flye [PATH] Path to a conda environment containing flye. Default: null.")
  println("      --conda_genelab [PATH] Path to a conda environment with genelab-utils installed. Default: null.")  
  println("      --conda_gtdbtk [PATH] Path to a conda environment containing gtdbtk. Default: null.")
  println("      --conda_humann3 [PATH] Path to a conda environment with humann3 installed. Default: null.")
  println("      --conda_kaiju [PATH] Path to a conda environment with kaiju installed. Default: null.")
  println("      --conda_kegg_decoder [PATH] Path to a conda environment with kegg decoder installed. Default: null.")
  println("      --conda_kofamscan [PATH] Path to a conda environment containing KOFAM SCAN. Default: null.")
  println("      --conda_kraken2 [PATH] Path to a conda environment containing Kraken 2. Default: null.") 
  println("      --conda_krakentools [PATH] Path to a conda environment with KrakenTools installed. Default: null.")
  println("      --conda_krona [PATH] Path to a conda environment containing Krona. Default: null.")
  println("      --conda_medaka [PATH] Path to a conda environment containing medaka. Default: null.")
  println("      --conda_megahit  [PATH] Path to a conda environment containing megahit. Default: null.")
  println("      --conda_metabat [PATH] Path to a conda environment containing metabat. Default: null.")
  println("      --conda_minimap2 [PATH] Path to a conda environment with minimap2 installed. Default: null.")
  println("      --conda_multiqc [PATH] Path to a conda environment with multiqc installed. Default: null.")
  println("      --conda_nanoplot [PATH] Path to a conda environment containing nanoplot. Default: null.")  
  println("      --conda_pavian [PATH] Path to an R conda environment with pavian installed. Default: null.")
  println("      --conda_porechop [PATH] Path to a conda environment containing porechop. Default: null.") 
  println("      --conda_prodigal [PATH] Path to a conda environment with prodigal installed. Default: null.")
  println("      --conda_rvis [PATH] Path to a conda environment with R packages required for visualization installed. Default: null.")
  println("      --conda_samtools [PATH] Path to a conda environment containing samtools. Default: null.")
  println("      --conda_spades [PATH] Path to a conda environment with spades installed. Default: null.")
  println("      --conda_zip [PATH] Path to a conda environment containing zip. Default: null.")
  println()
  println("Advanced users can edit the configuration files in the 'config' directory (namely, 'config/params.config', 'config/default.config', 'config/illumina.config', 'config/nanopore.config', 'config/profiles.config') for more control over default parameters and settings such as container choice, number of CPUs, memory per task, and other workflow options.")
  }

/************************************************
*********** Show pipeline parameters ************
*************************************************/

def printParams() {
def c_blue  = "\033[0;34m"
def c_reset = "\033[0m"
log.info """${c_blue}
         Nextflow Metagenomics Illumina Consensus Pipeline: $workflow.manifest.version
         
         You have set the following parameters:
         Profile: ${workflow.profile} 
         Input csv file : ${params.input_file}
         GLDS or OSD Accession : ${params.accession}
         GLDS Raw File Pattern: ${params.RawFilePattern}         
         Workflow : ${params.workflow}
         Nextflow Directory publishing mode: ${params.publishDir_mode}
         Nextflow Error strategy: ${params.errorStrategy}
         Use GTDBTK Scratch Location: ${params.use_gtdbtk_scratch_location}
         MultiQC configuration file: ${params.multiqc_config}
         Megahit Maximum Memory: ${params.max_mem}
         Pile-up Memory: ${params.pileup_mem}
         CAT block size: ${params.block_size}

         Host Removal Parameters:
         Host name: ${params.host_name}
         Host DB URL: ${params.host_url}
         Host DB FASTA for custom DB: ${params.host_fasta}

         MAG Parameters:
         Minimum completion: ${params.min_est_comp}
         Maximum redundancy: ${params.max_est_redund}
         Maximum strain heterogeneity: ${params.max_est_strain_het}
         Use Reduced Tree: ${params.reduced_tree}
 
         Output Directories:
         Raw or Merged reads: ${params.merged_dir}
         Filtered Reads: ${params.filtered_reads_dir}
         Trimmed Reads: ${params.trimmed_dir}
         Assembly-based Analysis: ${params.assembly_based_dir}
         Read-based Analysis: ${params.read_based_dir}

         Genelab Assay Suffix: ${params.assay_suffix}
         Additional Filename Prefix: ${params.additional_filename_prefix}

         Conda Environments:
         BBMap: ${params.conda_bbmap}
         bit: ${params.conda_bit}
         bowtie2: ${params.conda_bowtie2}
         CAT: ${params.conda_cat}
         checkm: ${params.conda_checkm}
         dorado: ${params.conda_dorado}
         fastp: ${params.conda_fastp}
         fastqc: ${params.conda_fastqc}
         filtlong: ${params.conda_filtlong}
         flye: ${params.conda_flye}
         genelab-utils: ${params.conda_genelab}        
         gtdbtk: ${params.conda_gtdbtk}
         humann3: ${params.conda_humann3}
         kaiju: ${params.conda_kaiju}
         kegg decoder: ${params.conda_kegg_decoder}
         kofamscan: ${params.conda_kofamscan}
         kraken2: ${params.conda_kraken2}
         krakentools: ${params.conda_krakentools}
         krona: ${params.conda_krona}
         medaka: ${params.conda_medaka}
         megahit: ${params.conda_megahit}
         metabat: ${params.conda_metabat}
         minimap2: ${params.conda_minimap2}
         multiqc: ${params.conda_multiqc}
         nanoplot: ${params.conda_nanoplot}
         pavian: ${params.conda_pavian}
         porechop: ${params.conda_porechop}
         prodigal: ${params.conda_prodigal}
         rvis: ${params.conda_rvis}
         samtools: ${params.conda_samtools}
         spades: ${params.conda_spades}
         zip: ${params.conda_zip}
         
         
         Databases:
         CAT Taxonomy: ${params.cat_taxonomy_dir}
         CAT DB sub directory: ${params.cat_db_sub_dir}
         CAT URL: ${params.CAT_DB_LINK}
         CAT DB: ${params.cat_db}
         Custom genome DB: ${params.custom_genome}
         KOFAM Scan: ${params.ko_db_dir}
         Kraken2 Host DB: ${params.host_db_dir}
         Human DB URL: ${params.human_db_url}
         Human DB: ${params.human_db_dir}
         Kraken2 DB URL: ${params.krakendb_url}
         Kraken2 DB: ${params.krakendb_dir}
         Kaiju DB: ${params.kaijudb_dir}
         Kaiju DB name: ${params.kaijudb_name}
         Metaphlan index: ${params.metaphlan_index}
         Metaphlan: ${params.metaphlan_db_dir}
         Chocophlan: ${params.chocophlan_dir}
         Uniref: ${params.uniref_dir}
         Utilities: ${params.utilities_dir}
         GTDBTK URL: ${params.GTDBTK_LINK}
         GTDBTK DB: ${params.gtdbtk_db_dir}
         ${c_reset}"""
}

// Illumina workflow
include { illumina } from "./workflows/illumina.nf"

// Nanopore workflow
include { nanopore } from "./workflows/nanopore.nf"


// Read-based workflow
include { read_based } from "./modules/read_based_processing.nf"

// Assembly-based workflow
include { assembly_based } from "./modules/assembly_based_processing.nf"

include { GET_RUNSHEET } from "./modules/create_runsheet.nf"


// Workflow to perform read-based analysis
workflow run_read_based_analysis {

    take:
        reads_per_sample
        metadata
        filtered_ch

    main:

        software_versions_ch = channel.empty()    
        read_based_res = read_based(reads_per_sample, metadata, filtered_ch, 
                                   params.krakendb_dir,
                                   params.kaijudb_dir,
                                   params.chocophlan_dir,
                                   params.uniref_dir,
                                   params.metaphlan_db_dir,
                                   params.utilities_dir)

         read_based_res.versions  | mix(software_versions_ch) | set{software_versions_ch}

    emit:
       // Kraken2
        kraken2_db                   = read_based_res.kraken2_db
        kraken2_multiqc_html         = read_based_res.kraken2_multiqc_html
        kraken2_multiqc_data         = read_based_res.kraken2_multiqc_data
        kraken2_krona_report         = read_based_res.kraken2_krona_report
        unfiltered_kraken2_table     = read_based_res.unfiltered_kraken2_table
        unfiltered_kraken2_barplot   = read_based_res.unfiltered_kraken2_barplot
        unfiltered_kraken2_html      = read_based_res.unfiltered_kraken2_html
        filtered_kraken2_table       = read_based_res.filtered_kraken2_table
        filtered_kraken2_barplot     = read_based_res.filtered_kraken2_barplot
        filtered_kraken2_html        = read_based_res.filtered_kraken2_html
        decontam_kraken2_table       = read_based_res.decontam_kraken2_table
        decontam_kraken2_result      = read_based_res.decontam_kraken2_result
        decontam_kraken2_fail        = read_based_res.decontam_kraken2_fail
        decontam_kraken2_barplot     = read_based_res.decontam_kraken2_barplot
        decontam_kraken2_html        = read_based_res.decontam_kraken2_html
        // Kaiju
        kaiju_db                     = read_based_res.kaiju_db
        kaiju_krona_report           = read_based_res.kaiju_krona_report
        unfiltered_kaiju_table       = read_based_res.unfiltered_kaiju_table
        unfiltered_kaiju_barplot     = read_based_res.unfiltered_kaiju_barplot
        unfiltered_kaiju_html        = read_based_res.unfiltered_kaiju_html
        filtered_kaiju_table         = read_based_res.filtered_kaiju_table
        filtered_kaiju_barplot       = read_based_res.filtered_kaiju_barplot
        filtered_kaiju_html          = read_based_res.filtered_kaiju_html
        decontam_kaiju_table         = read_based_res.decontam_kaiju_table
        decontam_kaiju_result        = read_based_res.decontam_kaiju_result
        decontam_kaiju_fail          = read_based_res.decontam_kaiju_fail
        decontam_kaiju_barplot       = read_based_res.decontam_kaiju_barplot
        decontam_kaiju_html          = read_based_res.decontam_kaiju_html
        // -------------- HUMAnN
        chocophlan_db                = read_based_res.chocophlan_db
        uniref_db                    = read_based_res.uniref_db
        metaphlan_db                 = read_based_res.metaphlan_db
        // Metaphlan taxonomy
        metaphlan_taxonomy           = read_based_res.taxonomy // metaphlan raw taxonomy
        metaphlan_krona_report       = read_based_res.metaphlan_krona_report
        unfiltered_metaphlan_table   = read_based_res.unfiltered_metaphlan_table
        unfiltered_metaphlan_barplot = read_based_res.unfiltered_metaphlan_barplot
        unfiltered_metaphlan_html    = read_based_res.unfiltered_metaphlan_html
        filtered_metaphlan_table     = read_based_res.filtered_metaphlan_table
        filtered_metaphlan_barplot   = read_based_res.filtered_metaphlan_barplot
        filtered_metaphlan_html      = read_based_res.filtered_metaphlan_html
        decontam_metaphlan_table     = read_based_res.decontam_metaphlan_table
        decontam_metaphlan_result    = read_based_res.decontam_metaphlan_result
        decontam_metaphlan_fail      = read_based_res.decontam_metaphlan_fail
        decontam_metaphlan_barplot   = read_based_res.decontam_metaphlan_barplot
        decontam_metaphlan_html      = read_based_res.decontam_metaphlan_html

        // ------------- Functions
        // Uniref gene families
        gene_families                = read_based_res.gene_families
        unfiltered_uniref_table      = read_based_res.unfiltered_uniref_table
        unfiltered_uniref_heatmap    = read_based_res.unfiltered_uniref_heatmap
        filtered_uniref_table        = read_based_res.filtered_uniref_table
        filtered_uniref_heatmap      = read_based_res.filtered_uniref_heatmap
        decontam_uniref_table        = read_based_res.decontam_uniref_table
        decontam_uniref_result       = read_based_res.decontam_uniref_result
        decontam_uniref_fail         = read_based_res.decontam_uniref_fail
        decontam_uniref_heatmap      = read_based_res.decontam_uniref_heatmap
        // KEGG Orthology (KO) table
        ko_table                     = read_based_res.ko_table
        unfiltered_ko_table          = read_based_res.unfiltered_ko_table
        unfiltered_ko_heatmap        = read_based_res.unfiltered_ko_heatmap
        filtered_ko_table            = read_based_res.filtered_ko_table
        filtered_ko_heatmap          = read_based_res.filtered_ko_heatmap
        decontam_ko_table            = read_based_res.decontam_ko_table
        decontam_ko_result           = read_based_res.decontam_ko_result
        decontam_ko_fail             = read_based_res.decontam_ko_fail
        decontam_ko_heatmap          = read_based_res.decontam_ko_heatmap
        // Pathway abundances
        path_abundances              = read_based_res.path_abundances
        unfiltered_path_table        = read_based_res.unfiltered_path_table
        unfiltered_path_heatmap      = read_based_res.unfiltered_path_heatmap
        filtered_path_table          = read_based_res.filtered_path_table
        filtered_path_heatmap        = read_based_res.filtered_path_heatmap
        decontam_path_table          = read_based_res.decontam_path_table
        decontam_path_result         = read_based_res.decontam_path_result
        decontam_path_fail           = read_based_res.decontam_path_fail
        decontam_path_heatmap        = read_based_res.decontam_path_heatmap
        // Pathway Coverages
        ungrouped_path_coverages     = read_based_res.ungrouped_path_coverages
        grouped_path_coverages       = read_based_res.grouped_path_coverages
        versions                     = software_versions_ch

}


// Workflow to perform assembly-based analysis
workflow run_assembly_based_analysis {

    take:
        metadata
        file_ch
        filtered_ch


    main:
        software_versions_ch = channel.empty()

        kofam_db             = params.ko_db_dir
        cat_db               = params.cat_db
        gtdbtk_db_dir        = params.gtdbtk_db_dir

        // Run assembly based workflow 
        assembly_based_res = assembly_based(metadata, file_ch, filtered_ch, kofam_db, 
                                            cat_db, gtdbtk_db_dir, 
                                            params.use_gtdbtk_scratch_location)


        assembly_based_res.versions | mix(software_versions_ch) | set{software_versions_ch}


    emit:
        // Databases
        kofam_db                           = assembly_based_res.kofam_db
        cat_db                             = assembly_based_res.cat_db
        gtdbk_db                           = assembly_based_res.gtdbk_db

        assembly                           = assembly_based_res.assembly
        assembly_log                       = assembly_based_res.assembly_log
        assembly_summary                   = assembly_based_res.assembly_summary
        
        mapping_info                       = assembly_based_res.mapping_info
        bam                                = assembly_based_res.bam
        genes_gff                          = assembly_based_res.genes_gff
        genes_aa_and_nt                    = assembly_based_res.genes_aa_and_nt // amino acid and nucleotide sequences
        annotation                         = assembly_based_res.annotation
        cat_taxonomy                       = assembly_based_res.taxonomy
        gene_tax_and_cov                   = assembly_based_res.gene_tax_and_cov
        contig_tax_and_cov                 = assembly_based_res.contig_tax_and_cov
        coverage                           = assembly_based_res.coverage
        // Gene-level taxonomy tables and heatmaps
        raw_gene_taxonomy                  = assembly_based_res.raw_gene_taxonomy
        norm_gene_taxonomy                 = assembly_based_res.norm_gene_taxonomy
        unfiltered_gene_taxonomy_table     = assembly_based_res.unfiltered_gene_taxonomy_table
        unfiltered_gene_taxonomy_heatmap   = assembly_based_res.unfiltered_gene_taxonomy_heatmap
        filtered_gene_taxonomy_table       = assembly_based_res.filtered_gene_taxonomy_table
        filtered_gene_taxonomy_heatmap     = assembly_based_res.filtered_gene_taxonomy_heatmap
        decontam_gene_taxonomy_table       = assembly_based_res.decontam_gene_taxonomy_table
        decontam_gene_taxonomy_result      = assembly_based_res.decontam_gene_taxonomy_result
        decontam_gene_taxonomy_fail        = assembly_based_res.decontam_gene_taxonomy_fail
        decontam_gene_taxonomy_heatmap     = assembly_based_res.decontam_gene_taxonomy_heatmap
        // Gene-level function tables and heatmaps
        raw_gene_function                  = assembly_based_res.raw_gene_function
        norm_gene_function                 = assembly_based_res.norm_gene_function
        unfiltered_gene_function_table     = assembly_based_res.unfiltered_gene_function_table
        unfiltered_gene_function_heatmap   = assembly_based_res.unfiltered_gene_function_heatmap
        filtered_gene_function_table       = assembly_based_res.filtered_gene_function_table
        filtered_gene_function_heatmap     = assembly_based_res.filtered_gene_function_heatmap
        decontam_gene_function_table       = assembly_based_res.decontam_gene_function_table
        decontam_gene_function_result      = assembly_based_res.decontam_gene_function_result
        decontam_gene_function_fail        = assembly_based_res.decontam_gene_function_fail
        decontam_gene_function_heatmap     = assembly_based_res.decontam_gene_function_heatmap
        // Contig-level taxonomy tables and heatmaps
        raw_contig_taxonomy                = assembly_based_res.raw_contig_taxonomy
        norm_contig_taxonomy               = assembly_based_res.norm_contig_taxonomy
        unfiltered_contig_taxonomy_table   = assembly_based_res.unfiltered_contig_taxonomy_table
        unfiltered_contig_taxonomy_heatmap = assembly_based_res.unfiltered_contig_taxonomy_heatmap
        filtered_contig_taxonomy_table     = assembly_based_res.filtered_contig_taxonomy_table
        filtered_contig_taxonomy_heatmap   = assembly_based_res.filtered_contig_taxonomy_heatmap
        decontam_contig_taxonomy_table     = assembly_based_res.decontam_contig_taxonomy_table
        decontam_contig_taxonomy_result    = assembly_based_res.decontam_contig_taxonomy_result
        decontam_contig_taxonomy_fail      = assembly_based_res.decontam_contig_taxonomy_fail
        decontam_contig_taxonomy_heatmap   = assembly_based_res.decontam_contig_taxonomy_heatmap

        assembly_depth                     =  assembly_based_res.assembly_depth
        // Binning results and summaries
        bins                               = assembly_based_res.bins // zipped bins
        bins_summary                       = assembly_based_res.bins_summary
        bins_checkm_results                = assembly_based_res.bins_checkm_results
        bins_overview_table                = assembly_based_res.bins_overview_table
        // MAG-level summaries and annotations
        mags                               = assembly_based_res.mags // zipped MAGs
        mags_summary                       = assembly_based_res.mags_summary
        mags_overview_table                = assembly_based_res.mags_overview_table
        mags_level_KO_annotations          = assembly_based_res.mags_level_KO_annotations
        mags_KO_annots_with_KEGG_decoder   = assembly_based_res.mags_KO_annots_with_KEGG_decoder

        assembly_processing_overview_table = assembly_based_res.assembly_processing_overview_table
        versions                           =  software_versions_ch
        failed_assemblies                  = assembly_based_res.failed_assemblies

}

// A function to delete white spaces from an input string and convert it to lower case 
def deleteWS(string){

    return string.replaceAll(/\s+/, '').toLowerCase()

}



workflow {

    main:
    // Print help and exit if requested
    if (params.help) { printHelp(); exit(0) }

    // Show pipeline parameters when debugging
    if (params.debug) { printParams() }

    // Terminal text color definitions (used in error messages)
    def c_back_bright_red = "\u001b[41;1m"
    def c_reset           = "\033[0m"

    // Sanity check : Test input requirement
    if (!params.accession &&  !params.input_file){
     
       error("""${c_back_bright_red}INPUT ERROR!
              Please supply either an accession (OSD or Genelab number) or an input CSV file
              y passing either to the --accession or --input_file parameter, respectively.
              ${c_reset}""")
    } 
        
     // Software Version Capturing - runsheet
     software_versions_ch                 = channel.empty()

     // ------------Initialize optional ouptuts
     // GET RUNSHEET outputs
     assay_table_res                      = channel.empty()
     zip_res                              = channel.empty()
     runsheet_res                         = channel.empty()

    //----- Nanopore outputs
    // merged reads
    cat_reads_res                         = channel.empty()
    cat_dir_reads_res                     = channel.empty()
    // Trimmed
    trimmed_reads_res                     = channel.empty()
    trimmed_log_res                       = channel.empty()
    trimmed_qc_res                        = channel.empty()
    trimmed_multiqc_res                   = channel.empty()
    zip_trimmed_multiqc_res               = channel.empty()
    // Human reads removed
    nohum_reads_res                       = channel.empty()
    nohum_qc_res                          = channel.empty()
    nohum_multiqc_res                     = channel.empty()
    zip_nohum_multiqc_res                 = channel.empty()
    //------Illumina outputs
    fastp_reads_res                       = channel.empty()
    fastp_log_res                         = channel.empty()

    // -------------------- Read-based Analysis Outputs
    // Kraken2
    kraken2_db_res                         = channel.empty()
    kraken2_multiqc_html_res               = channel.empty()
    kraken2_multiqc_data_res               = channel.empty()
    kraken2_krona_report_res               = channel.empty()
    unfiltered_kraken2_table_res           = channel.empty()
    unfiltered_kraken2_barplot_res         = channel.empty()
    unfiltered_kraken2_html_res            = channel.empty()
    filtered_kraken2_table_res             = channel.empty()
    filtered_kraken2_barplot_res           = channel.empty()
    filtered_kraken2_html_res              = channel.empty()
    decontam_kraken2_table_res             = channel.empty()
    decontam_kraken2_result_res            = channel.empty()
    decontam_kraken2_fail_res              = channel.empty()
    decontam_kraken2_barplot_res           = channel.empty()
    decontam_kraken2_html_res              = channel.empty()
    // Kaiju
    kaiju_db_res                           = channel.empty()
    kaiju_krona_report_res                 = channel.empty()
    unfiltered_kaiju_table_res             = channel.empty()
    unfiltered_kaiju_barplot_res           = channel.empty()
    unfiltered_kaiju_html_res              = channel.empty()
    filtered_kaiju_table_res               = channel.empty()
    filtered_kaiju_barplot_res             = channel.empty()
    filtered_kaiju_html_res                = channel.empty()
    decontam_kaiju_table_res               = channel.empty()
    decontam_kaiju_result_res              = channel.empty()
    decontam_kaiju_fail_res                = channel.empty()
    decontam_kaiju_barplot_res             = channel.empty()
    decontam_kaiju_html_res                = channel.empty()
    // -------------- HUMAnN
    chocophlan_db_res                      = channel.empty()
    uniref_db_res                          = channel.empty()
    metaphlan_db_res                       = channel.empty()
    // Metaphlan taxonomy
    metaphlan_taxonomy_res                 = channel.empty() // metaphlan raw taxonomy
    metaphlan_krona_report_res             = channel.empty()
    unfiltered_metaphlan_table_res         = channel.empty()
    unfiltered_metaphlan_barplot_res       = channel.empty()
    unfiltered_metaphlan_html_res          = channel.empty()
    filtered_metaphlan_table_res           = channel.empty()
    filtered_metaphlan_barplot_res         = channel.empty()
    filtered_metaphlan_html_res            = channel.empty()
    decontam_metaphlan_table_res           = channel.empty()
    decontam_metaphlan_result_res          = channel.empty()
    decontam_metaphlan_fail_res            = channel.empty()
    decontam_metaphlan_barplot_res         = channel.empty()
    decontam_metaphlan_html_res            = channel.empty()

    // ------------- Functions
    // Uniref gene families
    gene_families_res                      = channel.empty()
    unfiltered_uniref_table_res            = channel.empty()
    unfiltered_uniref_heatmap_res          = channel.empty()
    filtered_uniref_table_res              = channel.empty()
    filtered_uniref_heatmap_res            = channel.empty()
    decontam_uniref_table_res              = channel.empty()
    decontam_uniref_result_res             = channel.empty()
    decontam_uniref_fail_res               = channel.empty()
    decontam_uniref_heatmap_res            = channel.empty()
    // KEGG Orthology (KO) table
    ko_table_res                           = channel.empty()
    unfiltered_ko_table_res                = channel.empty()
    unfiltered_ko_heatmap_res              = channel.empty()
    filtered_ko_table_res                  = channel.empty()
    filtered_ko_heatmap_res                = channel.empty()
    decontam_ko_table_res                  = channel.empty()
    decontam_ko_result_res                 = channel.empty()
    decontam_ko_fail_res                   = channel.empty()
    decontam_ko_heatmap_res                = channel.empty()
    // Pathway abundances
    path_abundances_res                    = channel.empty()
    unfiltered_path_table_res              = channel.empty()
    unfiltered_path_heatmap_res            = channel.empty()
    filtered_path_table_res                = channel.empty()
    filtered_path_heatmap_res              = channel.empty()
    decontam_path_table_res                = channel.empty()
    decontam_path_result_res               = channel.empty()
    decontam_path_fail_res                 = channel.empty()
    decontam_path_heatmap_res              = channel.empty()

    // -------------------- Assembly-based Analysis Outputs
    // Databases
    kofam_db_res                           = channel.empty()
    cat_db_res                             = channel.empty()
    gtdbk_db_res                           = channel.empty()

    assembly_res                           = channel.empty()
    assembly_log_res                       = channel.empty()
    assembly_summary_res                   = channel.empty()
    
    mapping_info_res                       = channel.empty()
    bam_res                                = channel.empty()
    genes_gff_res                          = channel.empty()
    genes_aa_and_nt_res                    = channel.empty() // amino acid and nucleotide sequences
    annotation_res                         = channel.empty()
    cat_taxonomy_res                       = channel.empty()
    gene_tax_and_cov_res                   = channel.empty()
    contig_tax_and_cov_res                 = channel.empty()
    coverage_res                           = channel.empty()
    // Gene-level taxonomy tables and heatmaps
    raw_gene_taxonomy_res                  = channel.empty()
    norm_gene_taxonomy_res                 = channel.empty()
    unfiltered_gene_taxonomy_table_res     = channel.empty()
    unfiltered_gene_taxonomy_heatmap_res   = channel.empty()
    filtered_gene_taxonomy_table_res       = channel.empty()
    filtered_gene_taxonomy_heatmap_res     = channel.empty()
    decontam_gene_taxonomy_table_res       = channel.empty()
    decontam_gene_taxonomy_result_res      = channel.empty()
    decontam_gene_taxonomy_fail_res        = channel.empty()
    decontam_gene_taxonomy_heatmap_res     = channel.empty()
    // Gene-level function tables and heatmaps
    raw_gene_function_res                  = channel.empty()
    norm_gene_function_res                 = channel.empty()
    unfiltered_gene_function_table_res     = channel.empty()
    unfiltered_gene_function_heatmap_res   = channel.empty()
    filtered_gene_function_table_res       = channel.empty()
    filtered_gene_function_heatmap_res     = channel.empty()
    decontam_gene_function_table_res       = channel.empty()
    decontam_gene_function_result_res      = channel.empty()
    decontam_gene_function_fail_res        = channel.empty()
    decontam_gene_function_heatmap_res     = channel.empty()
    // Contig-level taxonomy tables and heatmaps
    raw_contig_taxonomy_res                = channel.empty()
    norm_contig_taxonomy_res               = channel.empty()
    unfiltered_contig_taxonomy_table_res   = channel.empty()
    unfiltered_contig_taxonomy_heatmap_res = channel.empty()
    filtered_contig_taxonomy_table_res     = channel.empty()
    filtered_contig_taxonomy_heatmap_res   = channel.empty()
    decontam_contig_taxonomy_table_res     = channel.empty()
    decontam_contig_taxonomy_result_res    = channel.empty()
    decontam_contig_taxonomy_fail_res      = channel.empty()
    decontam_contig_taxonomy_heatmap_res   = channel.empty()

    assembly_depth_res                     =  channel.empty()
    // Binning results and summaries
    bins_res                               = channel.empty() // zipped bins
    bins_summary_res                       = channel.empty()
    bins_checkm_results_res                = channel.empty()
    bins_overview_table_res                = channel.empty()
    // MAG-level summaries and annotations
    mags_res                               = channel.empty() // zipped MAGs
    mags_summary_res                       = channel.empty()
    mags_overview_table_res                = channel.empty()
    mags_level_KO_annotations_res          = channel.empty()
    mags_KO_annots_with_KEGG_decoder_res   = channel.empty()

    assembly_processing_overview_table_res = channel.empty()
    failed_assemblies_res                   = channel.empty()

     // Parse file input
       if(params.accession){

            GET_RUNSHEET(params.accession)
            GET_RUNSHEET.out.input_file
                .splitCsv(header:true)
                .set{file_ch}

            assay_table_res      = GET_RUNSHEET.out.assay_table
            zip_res              = GET_RUNSHEET.out.zip
            runsheet_res         = GET_RUNSHEET.out.input_file
            GET_RUNSHEET.out.version | mix(software_versions_ch) | set{software_versions_ch}

      }else{
 
            channel.fromPath(params.input_file, checkIfExists: true)
                .splitCsv(header:true)
                .set{file_ch}
      }


    if( params.technology == "illumina" ) {

         illumina_res = illumina(params.sample_type, file_ch)

         clean_reads          = illumina_res.clean_reads
         reads_per_sample     = illumina_res.reads_per_sample
         metadata             = illumina_res.metadata
         // Raw reads and QC results
         raw_qc               = illumina_res.raw_qc
         raw_multiqc          = illumina_res.raw_multiqc
         zip_raw_multiqc      = illumina_res.zip_raw_multiqc
         // Fastp filtered and trimmed reads and QC results
         fastp_reads_res      = illumina_res.fastp_reads  // first trimm
         fastp_log_res        = illumina_res.fastp_log
         filtered_reads       = illumina_res.filtered_reads // polyG trim
         filtered_log         = illumina_res.filtered_log
         filtered_qc          = illumina_res.filtered_qc
         filtered_multiqc     = illumina_res.filtered_multiqc
         zip_filtered_multiqc = illumina_res.zip_filtered_multiqc
         // Contaminant removed reads and QC results
         blank_removed_log    = illumina_res.blank_removed_log
         blank_removed_reads  = illumina_res.blank_removed_reads
         noblank_qc           = illumina_res.noblank_qc
         noblank_multiqc      = illumina_res.noblank_multiqc
         zip_noblank_multiqc  = illumina_res.zip_noblank_multiqc
         // Host removed reads and QC results
         host_db              = illumina_res.host_db
         nohost_reads         = illumina_res.nohost_reads
         nohost_qc            = illumina_res.nohost_qc
         nohost_multiqc       = illumina_res.nohost_multiqc
         zip_nohost_multiqc   = illumina_res.zip_nohost_multiqc
         illumina_res.software_versions | mix(software_versions_ch) | set{software_versions_ch}


    }else if(  params.technology == "nanopore" ) {


         nanopore_res = nanopore(params.input_type, params.sample_type, file_ch)
 
         clean_reads             = nanopore_res.clean_reads
         reads_per_sample        = nanopore_res.reads_per_sample
         metadata                = nanopore_res.metadata
         // Raw
         cat_reads_res           = nanopore_res.cat_reads
         cat_dir_reads_res       = nanopore_res.cat_dir_reads
         raw_qc                  = nanopore_res.raw_qc
         raw_multiqc             = nanopore_res.raw_multiqc
         zip_raw_multiqc         = nanopore_res.zip_raw_multiqc
         // Filtered
         filtered_reads          = nanopore_res.filtered_reads
         filtered_log            = nanopore_res.filtered_log
         filtered_qc             = nanopore_res.filtered_qc
         filtered_multiqc        = nanopore_res.filtered_multiqc
         zip_filtered_multiqc    = nanopore_res.zip_filtered_multiqc
         // Trimmed
         trimmed_reads_res       = nanopore_res.trimmed_reads
         trimmed_log_res         = nanopore_res.trimmed_log
         trimmed_qc_res          = nanopore_res.trimmed_qc
         trimmed_multiqc_res     = nanopore_res.trimmed_multiqc
         zip_trimmed_multiqc_res = nanopore_res.zip_trimmed_multiqc
         // Human reads removed
         nohum_reads_res         = nanopore_res.nohum_reads
         nohum_qc_res            = nanopore_res.nohum_qc
         nohum_multiqc_res       = nanopore_res.nohum_multiqc
         zip_nohum_multiqc_res   = nanopore_res.zip_nohum_multiqc
         // Blank removed
         blank_removed_log       = nanopore_res.blank_removed_log
         blank_removed_reads     = nanopore_res.blank_removed_reads
         noblank_qc              = nanopore_res.noblank_qc
         noblank_multiqc         = nanopore_res.noblank_multiqc
         zip_noblank_multiqc     = nanopore_res.zip_noblank_multiqc
         // Host removed
         host_db                 = nanopore_res.host_db
         nohost_reads            = nanopore_res.nohost_reads
         nohost_qc               = nanopore_res.nohost_qc
         nohost_multiqc          = nanopore_res.nohost_multiqc
         zip_nohost_multiqc      = nanopore_res.zip_nohost_multiqc         
         nanopore_res.software_versions | mix(software_versions_ch) | set{software_versions_ch}

    }else{

        error("""${c_back_bright_red}INPUT ERROR!
              You must specify a recognized technology by passing one of
              'illumina' or  'nanopore' to  the --technology parameter.
              'illumina' - Illumina short reads.
              'nanopore' - Oxford nanopore long reads.
              ${c_reset}""")

    }


    // Run the analysis based on selection i.e, read-based, assembly-based or both
    // it will run both by default
    if(params.workflow == 'read-based'){
           
        read_based_analysis_res = run_read_based_analysis(reads_per_sample, metadata, clean_reads)
        // -------------------- Read-based Analysis Outputs
       // Kraken2
        kraken2_db_res                   = read_based_analysis_res.kraken2_db
        kraken2_multiqc_html_res         = read_based_analysis_res.kraken2_multiqc_html
        kraken2_multiqc_data_res         = read_based_analysis_res.kraken2_multiqc_data
        kraken2_krona_report_res         = read_based_analysis_res.kraken2_krona_report
        unfiltered_kraken2_table_res     = read_based_analysis_res.unfiltered_kraken2_table
        unfiltered_kraken2_barplot_res   = read_based_analysis_res.unfiltered_kraken2_barplot
        unfiltered_kraken2_html_res      = read_based_analysis_res.unfiltered_kraken2_html
        filtered_kraken2_table_res       = read_based_analysis_res.filtered_kraken2_table
        filtered_kraken2_barplot_res     = read_based_analysis_res.filtered_kraken2_barplot
        filtered_kraken2_html_res        = read_based_analysis_res.filtered_kraken2_html
        decontam_kraken2_table_res       = read_based_analysis_res.decontam_kraken2_table
        decontam_kraken2_result_res      = read_based_analysis_res.decontam_kraken2_result
        decontam_kraken2_fail_res        = read_based_analysis_res.decontam_kraken2_fail
        decontam_kraken2_barplot_res     = read_based_analysis_res.decontam_kraken2_barplot
        decontam_kraken2_html_res        = read_based_analysis_res.decontam_kraken2_html
        // Kaiju
        kaiju_db_res                      = read_based_analysis_res.kaiju_db
        kaiju_krona_report_res            = read_based_analysis_res.kaiju_krona_report
        unfiltered_kaiju_table_res        = read_based_analysis_res.unfiltered_kaiju_table
        unfiltered_kaiju_barplot_res      = read_based_analysis_res.unfiltered_kaiju_barplot
        unfiltered_kaiju_html_res         = read_based_analysis_res.unfiltered_kaiju_html
        filtered_kaiju_table_res          = read_based_analysis_res.filtered_kaiju_table
        filtered_kaiju_barplot_res        = read_based_analysis_res.filtered_kaiju_barplot
        filtered_kaiju_html_res           = read_based_analysis_res.filtered_kaiju_html
        decontam_kaiju_table_res          = read_based_analysis_res.decontam_kaiju_table
        decontam_kaiju_result_res         = read_based_analysis_res.decontam_kaiju_result
        decontam_kaiju_fail_res           = read_based_analysis_res.decontam_kaiju_fail
        decontam_kaiju_barplot_res        = read_based_analysis_res.decontam_kaiju_barplot
        decontam_kaiju_html_res           = read_based_analysis_res.decontam_kaiju_html
        // -------------- HUMAnN
        chocophlan_db_res                 = read_based_analysis_res.chocophlan_db
        uniref_db_res                     = read_based_analysis_res.uniref_db
        metaphlan_db_res                  = read_based_analysis_res.metaphlan_db
        // Metaphlan taxonomy
        metaphlan_taxonomy_res            = read_based_analysis_res.metaphlan_taxonomy // metaphlan raw taxonomy
        metaphlan_krona_report_res        = read_based_analysis_res.metaphlan_krona_report
        unfiltered_metaphlan_table_res    = read_based_analysis_res.unfiltered_metaphlan_table
        unfiltered_metaphlan_barplot_res  = read_based_analysis_res.unfiltered_metaphlan_barplot
        unfiltered_metaphlan_html_res     = read_based_analysis_res.unfiltered_metaphlan_html
        filtered_metaphlan_table_res      = read_based_analysis_res.filtered_metaphlan_table
        filtered_metaphlan_barplot_res    = read_based_analysis_res.filtered_metaphlan_barplot
        filtered_metaphlan_html_res       = read_based_analysis_res.filtered_metaphlan_html
        decontam_metaphlan_table_res      = read_based_analysis_res.decontam_metaphlan_table
        decontam_metaphlan_result_res     = read_based_analysis_res.decontam_metaphlan_result
        decontam_metaphlan_fail_res       = read_based_analysis_res.decontam_metaphlan_fail
        decontam_metaphlan_barplot_res    = read_based_analysis_res.decontam_metaphlan_barplot
        decontam_metaphlan_html_res       = read_based_analysis_res.decontam_metaphlan_html

        // ------------- Functions
        // Uniref gene families
        gene_families_res                  = read_based_analysis_res.gene_families
        unfiltered_uniref_table_res        = read_based_analysis_res.unfiltered_uniref_table
        unfiltered_uniref_heatmap_res      = read_based_analysis_res.unfiltered_uniref_heatmap
        filtered_uniref_table_res          = read_based_analysis_res.filtered_uniref_table
        filtered_uniref_heatmap_res        = read_based_analysis_res.filtered_uniref_heatmap
        decontam_uniref_table_res          = read_based_analysis_res.decontam_uniref_table
        decontam_uniref_result_res         = read_based_analysis_res.decontam_uniref_result
        decontam_uniref_fail_res           = read_based_analysis_res.decontam_uniref_fail
        decontam_uniref_heatmap_res        = read_based_analysis_res.decontam_uniref_heatmap
        // KEGG Orthology (KO) table
        ko_table_res                       = read_based_analysis_res.ko_table
        unfiltered_ko_table_res            = read_based_analysis_res.unfiltered_ko_table
        unfiltered_ko_heatmap_res          = read_based_analysis_res.unfiltered_ko_heatmap
        filtered_ko_table_res              = read_based_analysis_res.filtered_ko_table
        filtered_ko_heatmap_res            = read_based_analysis_res.filtered_ko_heatmap
        decontam_ko_table_res              = read_based_analysis_res.decontam_ko_table
        decontam_ko_result_res             = read_based_analysis_res.decontam_ko_result
        decontam_ko_fail_res               = read_based_analysis_res.decontam_ko_fail
        decontam_ko_heatmap_res            = read_based_analysis_res.decontam_ko_heatmap
        // Pathway abundances
        path_abundances_res                = read_based_analysis_res.path_abundances
        unfiltered_path_table_res          = read_based_analysis_res.unfiltered_path_table
        unfiltered_path_heatmap_res        = read_based_analysis_res.unfiltered_path_heatmap
        filtered_path_table_res            = read_based_analysis_res.filtered_path_table
        filtered_path_heatmap_res          = read_based_analysis_res.filtered_path_heatmap
        decontam_path_table_res            = read_based_analysis_res.decontam_path_table
        decontam_path_result_res           = read_based_analysis_res.decontam_path_result
        decontam_path_fail_res             = read_based_analysis_res.decontam_path_fail
        decontam_path_heatmap_res          = read_based_analysis_res.decontam_path_heatmap
        read_based_analysis_res.versions | mix(software_versions_ch) | set{software_versions_ch}
          
    }else if(params.workflow == 'assembly-based') {

        assembly_based_analysis_res = run_assembly_based_analysis(metadata, file_ch, clean_reads)

        // -------------------- Assembly-based Analysis Outputs
        // Databases
        kofam_db_res                           = assembly_based_analysis_res.kofam_db
        cat_db_res                             = assembly_based_analysis_res.cat_db
        gtdbk_db_res                           = assembly_based_analysis_res.gtdbk_db

        assembly_res                           = assembly_based_analysis_res.assembly
        assembly_log_res                       = assembly_based_analysis_res.assembly_log
        assembly_summary_res                   = assembly_based_analysis_res.assembly_summary
        
        mapping_info_res                       = assembly_based_analysis_res.mapping_info
        bam_res                                = assembly_based_analysis_res.bam
        genes_gff_res                          = assembly_based_analysis_res.genes_gff
        genes_aa_and_nt_res                    = assembly_based_analysis_res.genes_aa_and_nt // amino acid and nucleotide sequences
        annotation_res                         = assembly_based_analysis_res.annotation
        cat_taxonomy_res                       = assembly_based_analysis_res.cat_taxonomy
        gene_tax_and_cov_res                   = assembly_based_analysis_res.gene_tax_and_cov
        contig_tax_and_cov_res                 = assembly_based_analysis_res.contig_tax_and_cov
        coverage_res                           = assembly_based_analysis_res.coverage
        // Gene-level taxonomy tables and heatmaps
        raw_gene_taxonomy_res                  = assembly_based_analysis_res.raw_gene_taxonomy
        norm_gene_taxonomy_res                 = assembly_based_analysis_res.norm_gene_taxonomy
        unfiltered_gene_taxonomy_table_res     = assembly_based_analysis_res.unfiltered_gene_taxonomy_table
        unfiltered_gene_taxonomy_heatmap_res   = assembly_based_analysis_res.unfiltered_gene_taxonomy_heatmap
        filtered_gene_taxonomy_table_res       = assembly_based_analysis_res.filtered_gene_taxonomy_table
        filtered_gene_taxonomy_heatmap_res     = assembly_based_analysis_res.filtered_gene_taxonomy_heatmap
        decontam_gene_taxonomy_table_res       = assembly_based_analysis_res.decontam_gene_taxonomy_table
        decontam_gene_taxonomy_result_res      = assembly_based_analysis_res.decontam_gene_taxonomy_result
        decontam_gene_taxonomy_fail_res        = assembly_based_analysis_res.decontam_gene_taxonomy_fail
        decontam_gene_taxonomy_heatmap_res     = assembly_based_analysis_res.decontam_gene_taxonomy_heatmap
        // Gene-level function tables and heatmaps
        raw_gene_function_res                  = assembly_based_analysis_res.raw_gene_function
        norm_gene_function_res                 = assembly_based_analysis_res.norm_gene_function
        unfiltered_gene_function_table_res     = assembly_based_analysis_res.unfiltered_gene_function_table
        unfiltered_gene_function_heatmap_res   = assembly_based_analysis_res.unfiltered_gene_function_heatmap
        filtered_gene_function_table_res       = assembly_based_analysis_res.filtered_gene_function_table
        filtered_gene_function_heatmap_res     = assembly_based_analysis_res.filtered_gene_function_heatmap
        decontam_gene_function_table_res       = assembly_based_analysis_res.decontam_gene_function_table
        decontam_gene_function_result_res      = assembly_based_analysis_res.decontam_gene_function_result
        decontam_gene_function_fail_res        = assembly_based_analysis_res.decontam_gene_function_fail
        decontam_gene_function_heatmap_res     = assembly_based_analysis_res.decontam_gene_function_heatmap
        // Contig-level taxonomy tables and heatmaps
        raw_contig_taxonomy_res                = assembly_based_analysis_res.raw_contig_taxonomy
        norm_contig_taxonomy_res               = assembly_based_analysis_res.norm_contig_taxonomy
        unfiltered_contig_taxonomy_table_res   = assembly_based_analysis_res.unfiltered_contig_taxonomy_table
        unfiltered_contig_taxonomy_heatmap_res = assembly_based_analysis_res.unfiltered_contig_taxonomy_heatmap
        filtered_contig_taxonomy_table_res     = assembly_based_analysis_res.filtered_contig_taxonomy_table
        filtered_contig_taxonomy_heatmap_res   = assembly_based_analysis_res.filtered_contig_taxonomy_heatmap
        decontam_contig_taxonomy_table_res     = assembly_based_analysis_res.decontam_contig_taxonomy_table
        decontam_contig_taxonomy_result_res    = assembly_based_analysis_res.decontam_contig_taxonomy_result
        decontam_contig_taxonomy_fail_res      = assembly_based_analysis_res.decontam_contig_taxonomy_fail
        decontam_contig_taxonomy_heatmap_res   = assembly_based_analysis_res.decontam_contig_taxonomy_heatmap

        assembly_depth_res                     =  assembly_based_analysis_res.assembly_depth
        // Binning results and summaries
        bins_res                               = assembly_based_analysis_res.bins // zipped bins
        bins_summary_res                       = assembly_based_analysis_res.bins_summary
        bins_checkm_results_res                = assembly_based_analysis_res.bins_checkm_results
        bins_overview_table_res                = assembly_based_analysis_res.bins_overview_table
        // MAG-level summaries and annotations
        mags_res                               = assembly_based_analysis_res.mags // zipped MAGs
        mags_summary_res                       = assembly_based_analysis_res.mags_summary
        mags_overview_table_res                = assembly_based_analysis_res.mags_overview_table
        mags_level_KO_annotations_res          = assembly_based_analysis_res.mags_level_KO_annotations
        mags_KO_annots_with_KEGG_decoder_res   = assembly_based_analysis_res.mags_KO_annots_with_KEGG_decoder

        assembly_processing_overview_table_res = assembly_based_analysis_res.assembly_processing_overview_table
        failed_assemblies_res                  = assembly_based_analysis_res.failed_assemblies
        assembly_based_analysis_res.versions | mix(software_versions_ch) | set{software_versions_ch}

    }else{

        read_based_analysis_res = run_read_based_analysis(reads_per_sample, metadata, clean_reads)
        assembly_based_analysis_res = run_assembly_based_analysis(metadata, file_ch, clean_reads)
        
        // Read-based analysis results
        kraken2_db_res                   = read_based_analysis_res.kraken2_db
        kraken2_multiqc_html_res         = read_based_analysis_res.kraken2_multiqc_html
        kraken2_multiqc_data_res         = read_based_analysis_res.kraken2_multiqc_data
        kraken2_krona_report_res         = read_based_analysis_res.kraken2_krona_report
        unfiltered_kraken2_table_res     = read_based_analysis_res.unfiltered_kraken2_table
        unfiltered_kraken2_barplot_res   = read_based_analysis_res.unfiltered_kraken2_barplot
        unfiltered_kraken2_html_res      = read_based_analysis_res.unfiltered_kraken2_html
        filtered_kraken2_table_res       = read_based_analysis_res.filtered_kraken2_table
        filtered_kraken2_barplot_res     = read_based_analysis_res.filtered_kraken2_barplot
        filtered_kraken2_html_res        = read_based_analysis_res.filtered_kraken2_html
        decontam_kraken2_table_res       = read_based_analysis_res.decontam_kraken2_table
        decontam_kraken2_result_res      = read_based_analysis_res.decontam_kraken2_result
        decontam_kraken2_fail_res        = read_based_analysis_res.decontam_kraken2_fail
        decontam_kraken2_barplot_res     = read_based_analysis_res.decontam_kraken2_barplot
        decontam_kraken2_html_res        = read_based_analysis_res.decontam_kraken2_html
        // Kaiju
        kaiju_db_res                      = read_based_analysis_res.kaiju_db
        kaiju_krona_report_res            = read_based_analysis_res.kaiju_krona_report
        unfiltered_kaiju_table_res        = read_based_analysis_res.unfiltered_kaiju_table
        unfiltered_kaiju_barplot_res      = read_based_analysis_res.unfiltered_kaiju_barplot
        unfiltered_kaiju_html_res         = read_based_analysis_res.unfiltered_kaiju_html
        filtered_kaiju_table_res          = read_based_analysis_res.filtered_kaiju_table
        filtered_kaiju_barplot_res        = read_based_analysis_res.filtered_kaiju_barplot
        filtered_kaiju_html_res           = read_based_analysis_res.filtered_kaiju_html
        decontam_kaiju_table_res          = read_based_analysis_res.decontam_kaiju_table
        decontam_kaiju_result_res         = read_based_analysis_res.decontam_kaiju_result
        decontam_kaiju_fail_res           = read_based_analysis_res.decontam_kaiju_fail
        decontam_kaiju_barplot_res        = read_based_analysis_res.decontam_kaiju_barplot
        decontam_kaiju_html_res           = read_based_analysis_res.decontam_kaiju_html
        // -------------- HUMAnN
        chocophlan_db_res                 = read_based_analysis_res.chocophlan_db
        uniref_db_res                     = read_based_analysis_res.uniref_db
        metaphlan_db_res                  = read_based_analysis_res.metaphlan_db
        // Metaphlan taxonomy
        metaphlan_taxonomy_res            = read_based_analysis_res.metaphlan_taxonomy // metaphlan raw taxonomy
        metaphlan_krona_report_res        = read_based_analysis_res.metaphlan_krona_report
        unfiltered_metaphlan_table_res    = read_based_analysis_res.unfiltered_metaphlan_table
        unfiltered_metaphlan_barplot_res  = read_based_analysis_res.unfiltered_metaphlan_barplot
        unfiltered_metaphlan_html_res     = read_based_analysis_res.unfiltered_metaphlan_html
        filtered_metaphlan_table_res      = read_based_analysis_res.filtered_metaphlan_table
        filtered_metaphlan_barplot_res    = read_based_analysis_res.filtered_metaphlan_barplot
        filtered_metaphlan_html_res       = read_based_analysis_res.filtered_metaphlan_html
        decontam_metaphlan_table_res      = read_based_analysis_res.decontam_metaphlan_table
        decontam_metaphlan_result_res     = read_based_analysis_res.decontam_metaphlan_result
        decontam_metaphlan_fail_res       = read_based_analysis_res.decontam_metaphlan_fail
        decontam_metaphlan_barplot_res    = read_based_analysis_res.decontam_metaphlan_barplot
        decontam_metaphlan_html_res       = read_based_analysis_res.decontam_metaphlan_html

        // ------------- Functions
        // Uniref gene families
        gene_families_res                  = read_based_analysis_res.gene_families
        unfiltered_uniref_table_res        = read_based_analysis_res.unfiltered_uniref_table
        unfiltered_uniref_heatmap_res      = read_based_analysis_res.unfiltered_uniref_heatmap
        filtered_uniref_table_res          = read_based_analysis_res.filtered_uniref_table
        filtered_uniref_heatmap_res        = read_based_analysis_res.filtered_uniref_heatmap
        decontam_uniref_table_res          = read_based_analysis_res.decontam_uniref_table
        decontam_uniref_result_res         = read_based_analysis_res.decontam_uniref_result
        decontam_uniref_fail_res           = read_based_analysis_res.decontam_uniref_fail
        decontam_uniref_heatmap_res        = read_based_analysis_res.decontam_uniref_heatmap
        // KEGG Orthology (KO) table
        ko_table_res                       = read_based_analysis_res.ko_table
        unfiltered_ko_table_res            = read_based_analysis_res.unfiltered_ko_table
        unfiltered_ko_heatmap_res          = read_based_analysis_res.unfiltered_ko_heatmap
        filtered_ko_table_res              = read_based_analysis_res.filtered_ko_table
        filtered_ko_heatmap_res            = read_based_analysis_res.filtered_ko_heatmap
        decontam_ko_table_res              = read_based_analysis_res.decontam_ko_table
        decontam_ko_result_res             = read_based_analysis_res.decontam_ko_result
        decontam_ko_fail_res               = read_based_analysis_res.decontam_ko_fail
        decontam_ko_heatmap_res            = read_based_analysis_res.decontam_ko_heatmap
        // Pathway abundances
        path_abundances_res                = read_based_analysis_res.path_abundances
        unfiltered_path_table_res          = read_based_analysis_res.unfiltered_path_table
        unfiltered_path_heatmap_res        = read_based_analysis_res.unfiltered_path_heatmap
        filtered_path_table_res            = read_based_analysis_res.filtered_path_table
        filtered_path_heatmap_res          = read_based_analysis_res.filtered_path_heatmap
        decontam_path_table_res            = read_based_analysis_res.decontam_path_table
        decontam_path_result_res           = read_based_analysis_res.decontam_path_result
        decontam_path_fail_res             = read_based_analysis_res.decontam_path_fail
        decontam_path_heatmap_res          = read_based_analysis_res.decontam_path_heatmap
        read_based_analysis_res.versions | mix(software_versions_ch) | set{software_versions_ch}

        // -------------------- Assembly-based Analysis Outputs
        // Databases
        kofam_db_res                           = assembly_based_analysis_res.kofam_db
        cat_db_res                             = assembly_based_analysis_res.cat_db
        gtdbk_db_res                           = assembly_based_analysis_res.gtdbk_db

        assembly_res                           = assembly_based_analysis_res.assembly
        assembly_log_res                       = assembly_based_analysis_res.assembly_log
        assembly_summary_res                   = assembly_based_analysis_res.assembly_summary
        
        mapping_info_res                       = assembly_based_analysis_res.mapping_info
        bam_res                                = assembly_based_analysis_res.bam
        genes_gff_res                          = assembly_based_analysis_res.genes_gff
        genes_aa_and_nt_res                    = assembly_based_analysis_res.genes_aa_and_nt // amino acid and nucleotide sequences
        annotation_res                         = assembly_based_analysis_res.annotation
        cat_taxonomy_res                       = assembly_based_analysis_res.cat_taxonomy
        gene_tax_and_cov_res                   = assembly_based_analysis_res.gene_tax_and_cov
        contig_tax_and_cov_res                 = assembly_based_analysis_res.contig_tax_and_cov
        coverage_res                           = assembly_based_analysis_res.coverage
        // Gene-level taxonomy tables and heatmaps
        raw_gene_taxonomy_res                  = assembly_based_analysis_res.raw_gene_taxonomy
        norm_gene_taxonomy_res                 = assembly_based_analysis_res.norm_gene_taxonomy
        unfiltered_gene_taxonomy_table_res     = assembly_based_analysis_res.unfiltered_gene_taxonomy_table
        unfiltered_gene_taxonomy_heatmap_res   = assembly_based_analysis_res.unfiltered_gene_taxonomy_heatmap
        filtered_gene_taxonomy_table_res       = assembly_based_analysis_res.filtered_gene_taxonomy_table
        filtered_gene_taxonomy_heatmap_res     = assembly_based_analysis_res.filtered_gene_taxonomy_heatmap
        decontam_gene_taxonomy_table_res       = assembly_based_analysis_res.decontam_gene_taxonomy_table
        decontam_gene_taxonomy_result_res      = assembly_based_analysis_res.decontam_gene_taxonomy_result
        decontam_gene_taxonomy_fail_res        = assembly_based_analysis_res.decontam_gene_taxonomy_fail
        decontam_gene_taxonomy_heatmap_res     = assembly_based_analysis_res.decontam_gene_taxonomy_heatmap
        // Gene-level function tables and heatmaps
        raw_gene_function_res                  = assembly_based_analysis_res.raw_gene_function
        norm_gene_function_res                 = assembly_based_analysis_res.norm_gene_function
        unfiltered_gene_function_table_res     = assembly_based_analysis_res.unfiltered_gene_function_table
        unfiltered_gene_function_heatmap_res   = assembly_based_analysis_res.unfiltered_gene_function_heatmap
        filtered_gene_function_table_res       = assembly_based_analysis_res.filtered_gene_function_table
        filtered_gene_function_heatmap_res     = assembly_based_analysis_res.filtered_gene_function_heatmap
        decontam_gene_function_table_res       = assembly_based_analysis_res.decontam_gene_function_table
        decontam_gene_function_result_res      = assembly_based_analysis_res.decontam_gene_function_result
        decontam_gene_function_fail_res        = assembly_based_analysis_res.decontam_gene_function_fail
        decontam_gene_function_heatmap_res     = assembly_based_analysis_res.decontam_gene_function_heatmap
        // Contig-level taxonomy tables and heatmaps
        raw_contig_taxonomy_res                = assembly_based_analysis_res.raw_contig_taxonomy
        norm_contig_taxonomy_res               = assembly_based_analysis_res.norm_contig_taxonomy
        unfiltered_contig_taxonomy_table_res   = assembly_based_analysis_res.unfiltered_contig_taxonomy_table
        unfiltered_contig_taxonomy_heatmap_res = assembly_based_analysis_res.unfiltered_contig_taxonomy_heatmap
        filtered_contig_taxonomy_table_res     = assembly_based_analysis_res.filtered_contig_taxonomy_table
        filtered_contig_taxonomy_heatmap_res   = assembly_based_analysis_res.filtered_contig_taxonomy_heatmap
        decontam_contig_taxonomy_table_res     = assembly_based_analysis_res.decontam_contig_taxonomy_table
        decontam_contig_taxonomy_result_res    = assembly_based_analysis_res.decontam_contig_taxonomy_result
        decontam_contig_taxonomy_fail_res      = assembly_based_analysis_res.decontam_contig_taxonomy_fail
        decontam_contig_taxonomy_heatmap_res   = assembly_based_analysis_res.decontam_contig_taxonomy_heatmap

        assembly_depth_res                     =  assembly_based_analysis_res.assembly_depth
        // Binning results and summaries
        bins_res                               = assembly_based_analysis_res.bins // zipped bins
        bins_summary_res                       = assembly_based_analysis_res.bins_summary
        bins_checkm_results_res                = assembly_based_analysis_res.bins_checkm_results
        bins_overview_table_res                = assembly_based_analysis_res.bins_overview_table
        // MAG-level summaries and annotations
        mags_res                               = assembly_based_analysis_res.mags // zipped MAGs
        mags_summary_res                       = assembly_based_analysis_res.mags_summary
        mags_overview_table_res                = assembly_based_analysis_res.mags_overview_table
        mags_level_KO_annotations_res          = assembly_based_analysis_res.mags_level_KO_annotations
        mags_KO_annots_with_KEGG_decoder_res   = assembly_based_analysis_res.mags_KO_annots_with_KEGG_decoder

        assembly_processing_overview_table_res = assembly_based_analysis_res.assembly_processing_overview_table
        failed_assemblies_res                  = assembly_based_analysis_res.failed_assemblies
        assembly_based_analysis_res.versions | mix(software_versions_ch) | set{software_versions_ch}
    }


     // Software Version Capturing - combining all captured software versions
     nf_version          = "Nextflow Version ".concat("${nextflow.version}")
     nextflow_version_ch = channel.value(nf_version)
     workflow_version    = "Metagenomics ".concat("${workflow.manifest.version}")
     workflow_version_ch =  channel.value(workflow_version)

     //  Write software versions to file
     software_versions_ch | map { ver_file -> ver_file.text.strip() }
                          | unique
                          | mix(nextflow_version_ch)
                          | mix(workflow_version_ch)
                          | collectFile(name: "software_versions.txt", newLine: true, cache: false) 
                          | set{metadata_res}

    workflow.onComplete = {

        def c_bright_green = "\u001b[32;1m"

        println("${c_bright_green}Pipeline completed at: $workflow.complete")
        println("""Execution status: ${ workflow.success ? 'OK' : "${c_back_bright_red}failed" }""")
        log.info ( workflow.success ? "\nDone! Workflow completed without any error\n" : "Oops .. something went wrong${c_reset}" )

        if ( workflow.success ) {

            println("Merged/Raw outputs location: ${params.merged_dir}")
            println("Filtered outputs location: ${params.filtered_dir}")
            println("Read-based Analysis: ${params.read_based_dir}")
            println("Assembly-based Analysis: ${params.assembly_based_dir}")
            println("Software versions location: ${params.metadata_dir}")
            println("Pipeline tracing/visualization files location:  ../Resource_Usage${c_reset}")
            println()
        }

    }

    publish:
        // ------------------- Inputs
        assay_table                     = assay_table_res
        zip                             = zip_res
        runsheet                        = runsheet_res
       
        cat_reads                       = cat_reads_res
        cat_dir_reads                   = cat_dir_reads_res
        // Raw
        raw_qc                          = raw_qc
        raw_multiqc                     = raw_multiqc
        zip_raw_multiqc                 = zip_raw_multiqc
        // Filtered
        fastp_reads                     = fastp_reads_res
        fastp_log                       = fastp_log_res
        filtered_reads                  = filtered_reads
        filtered_log                    = filtered_log
        filtered_qc                     = filtered_qc
        filtered_multiqc                = filtered_multiqc
        zip_filtered_multiqc            = zip_filtered_multiqc
        // Trimmed
        trimmed_reads                   = trimmed_reads_res
        trimmed_log                     = trimmed_log_res
        trimmed_qc                      = trimmed_qc_res
        trimmed_multiqc                 = trimmed_multiqc_res
        zip_trimmed_multiqc             = zip_trimmed_multiqc_res
        // Human reads removed
        nohum_reads                     = nohum_reads_res
        nohum_qc                        = nohum_qc_res
        nohum_multiqc                   = nohum_multiqc_res
        zip_nohum_multiqc               = zip_nohum_multiqc_res
        // Blank removed
        blank_removed_log               = blank_removed_log
        blank_removed_reads             = blank_removed_reads
        noblank_qc                      = noblank_qc
        noblank_multiqc                 = noblank_multiqc
        zip_noblank_multiqc             = zip_noblank_multiqc
        // Host removed
        host_db                         = host_db
        nohost_reads                    = nohost_reads
        nohost_qc                       = nohost_qc
        nohost_multiqc                  = nohost_multiqc
        zip_nohost_multiqc              = zip_nohost_multiqc         
        // -------------------- Read-based Analysis Outputs
        // Kraken2
        kraken2_db                       = kraken2_db_res
        kraken2_multiqc_html             = kraken2_multiqc_html_res
        kraken2_multiqc_data             = kraken2_multiqc_data_res
        kraken2_krona_report             = kraken2_krona_report_res
        unfiltered_kraken2_table         = unfiltered_kraken2_table_res
        unfiltered_kraken2_barplot       = unfiltered_kraken2_barplot_res
        unfiltered_kraken2_html          = unfiltered_kraken2_html_res
        filtered_kraken2_table           = filtered_kraken2_table_res
        filtered_kraken2_barplot         = filtered_kraken2_barplot_res
        filtered_kraken2_html            = filtered_kraken2_html_res
        decontam_kraken2_table           = decontam_kraken2_table_res
        decontam_kraken2_result          = decontam_kraken2_result_res
        decontam_kraken2_fail            = decontam_kraken2_fail_res
        decontam_kraken2_barplot         = decontam_kraken2_barplot_res
        decontam_kraken2_html            = decontam_kraken2_html_res
        // Kaiju
        kaiju_db                          = kaiju_db_res
        kaiju_krona_report                = kaiju_krona_report_res
        unfiltered_kaiju_table            = unfiltered_kaiju_table_res
        unfiltered_kaiju_barplot          = unfiltered_kaiju_barplot_res
        unfiltered_kaiju_html             = unfiltered_kaiju_html_res
        filtered_kaiju_table              = filtered_kaiju_table_res
        filtered_kaiju_barplot            = filtered_kaiju_barplot_res
        filtered_kaiju_html               = filtered_kaiju_html_res
        decontam_kaiju_table              = decontam_kaiju_table_res
        decontam_kaiju_result             = decontam_kaiju_result_res
        decontam_kaiju_fail               = decontam_kaiju_fail_res
        decontam_kaiju_barplot            = decontam_kaiju_barplot_res
        decontam_kaiju_html               = decontam_kaiju_html_res
        // -------------- HUMAnN
        chocophlan_db                     = chocophlan_db_res
        uniref_db                         = uniref_db_res
        metaphlan_db                      = metaphlan_db_res
        // Metaphlan taxonomy
        metaphlan_taxonomy                = metaphlan_taxonomy_res // metaphlan raw taxonomy
        metaphlan_krona_report            = metaphlan_krona_report_res
        unfiltered_metaphlan_table        = unfiltered_metaphlan_table_res
        unfiltered_metaphlan_barplot      = unfiltered_metaphlan_barplot_res
        unfiltered_metaphlan_html         = unfiltered_metaphlan_html_res
        filtered_metaphlan_table          = filtered_metaphlan_table_res
        filtered_metaphlan_barplot        = filtered_metaphlan_barplot_res
        filtered_metaphlan_html           = filtered_metaphlan_html_res
        decontam_metaphlan_table          = decontam_metaphlan_table_res
        decontam_metaphlan_result         = decontam_metaphlan_result_res
        decontam_metaphlan_fail           = decontam_metaphlan_fail_res
        decontam_metaphlan_barplot        = decontam_metaphlan_barplot_res
        decontam_metaphlan_html           = decontam_metaphlan_html_res

        // ------------- Functions
        // Uniref gene families
        gene_families                      = gene_families_res
        unfiltered_uniref_table            = unfiltered_uniref_table_res
        unfiltered_uniref_heatmap          = unfiltered_uniref_heatmap_res
        filtered_uniref_table              = filtered_uniref_table_res
        filtered_uniref_heatmap            = filtered_uniref_heatmap_res
        decontam_uniref_table              = decontam_uniref_table_res
        decontam_uniref_result             = decontam_uniref_result_res
        decontam_uniref_fail               = decontam_uniref_fail_res
        decontam_uniref_heatmap            = decontam_uniref_heatmap_res
        // KEGG Orthology (KO) table
        ko_table                           = ko_table_res
        unfiltered_ko_table                = unfiltered_ko_table_res
        unfiltered_ko_heatmap              = unfiltered_ko_heatmap_res
        filtered_ko_table                  = filtered_ko_table_res
        filtered_ko_heatmap                = filtered_ko_heatmap_res
        decontam_ko_table                  = decontam_ko_table_res
        decontam_ko_result                 = decontam_ko_result_res
        decontam_ko_fail                   = decontam_ko_fail_res
        decontam_ko_heatmap                = decontam_ko_heatmap_res
        // Pathway abundances
        path_abundances                    = path_abundances_res
        unfiltered_path_table              = unfiltered_path_table_res
        unfiltered_path_heatmap            = unfiltered_path_heatmap_res
        filtered_path_table                = filtered_path_table_res
        filtered_path_heatmap              = filtered_path_heatmap_res
        decontam_path_table                = decontam_path_table_res
        decontam_path_result               = decontam_path_result_res
        decontam_path_fail                 = decontam_path_fail_res
        decontam_path_heatmap              = decontam_path_heatmap_res

        // -------------------- Assembly-based Analysis Outputs
        // Databases
        kofam_db                           = kofam_db_res
        cat_db                             = cat_db_res
        gtdbk_db                           = gtdbk_db_res

        assembly                           = assembly_res
        assembly_log                       = assembly_log_res
        assembly_summary                   = assembly_summary_res
        
        mapping_info                       = mapping_info_res
        bam                                = bam_res
        genes_gff                          = genes_gff_res
        genes_aa_and_nt                    = genes_aa_and_nt_res // amino acid and nucleotide sequences
        annotation                         = annotation_res
        cat_taxonomy                       = cat_taxonomy_res
        gene_tax_and_cov                   = gene_tax_and_cov_res
        contig_tax_and_cov                 = contig_tax_and_cov_res
        coverage                           = coverage_res
        // Gene-level taxonomy tables and heatmaps
        raw_gene_taxonomy                  = raw_gene_taxonomy_res
        norm_gene_taxonomy                 = norm_gene_taxonomy_res
        unfiltered_gene_taxonomy_table     = unfiltered_gene_taxonomy_table_res
        unfiltered_gene_taxonomy_heatmap   = unfiltered_gene_taxonomy_heatmap_res
        filtered_gene_taxonomy_table       = filtered_gene_taxonomy_table_res
        filtered_gene_taxonomy_heatmap     = filtered_gene_taxonomy_heatmap_res
        decontam_gene_taxonomy_table       = decontam_gene_taxonomy_table_res
        decontam_gene_taxonomy_result      = decontam_gene_taxonomy_result_res
        decontam_gene_taxonomy_fail        = decontam_gene_taxonomy_fail_res
        decontam_gene_taxonomy_heatmap     = decontam_gene_taxonomy_heatmap_res
        // Gene-level function tables and heatmaps
        raw_gene_function                  = raw_gene_function_res
        norm_gene_function                 = norm_gene_function_res
        unfiltered_gene_function_table     = unfiltered_gene_function_table_res
        unfiltered_gene_function_heatmap   = unfiltered_gene_function_heatmap_res
        filtered_gene_function_table       = filtered_gene_function_table_res
        filtered_gene_function_heatmap     = filtered_gene_function_heatmap_res
        decontam_gene_function_table       = decontam_gene_function_table_res
        decontam_gene_function_result      = decontam_gene_function_result_res
        decontam_gene_function_fail        = decontam_gene_function_fail_res
        decontam_gene_function_heatmap     = decontam_gene_function_heatmap_res
        // Contig-level taxonomy tables and heatmaps
        raw_contig_taxonomy                = raw_contig_taxonomy_res
        norm_contig_taxonomy               = norm_contig_taxonomy_res
        unfiltered_contig_taxonomy_table   = unfiltered_contig_taxonomy_table_res
        unfiltered_contig_taxonomy_heatmap = unfiltered_contig_taxonomy_heatmap_res
        filtered_contig_taxonomy_table     = filtered_contig_taxonomy_table_res
        filtered_contig_taxonomy_heatmap   = filtered_contig_taxonomy_heatmap_res
        decontam_contig_taxonomy_table     = decontam_contig_taxonomy_table_res
        decontam_contig_taxonomy_result    = decontam_contig_taxonomy_result_res
        decontam_contig_taxonomy_fail      = decontam_contig_taxonomy_fail_res
        decontam_contig_taxonomy_heatmap   = decontam_contig_taxonomy_heatmap_res

        assembly_depth                     =  assembly_depth_res
        // Binning results and summaries
        bins                               = bins_res // zipped bins
        bins_summary                       = bins_summary_res
        bins_checkm_results                = bins_checkm_results_res
        bins_overview_table                = bins_overview_table_res
        // MAG-level summaries and annotations
        mags                               = mags_res // zipped MAGs
        mags_summary                       = mags_summary_res
        mags_overview_table                = mags_overview_table_res
        mags_level_KO_annotations          = mags_level_KO_annotations_res
        mags_KO_annots_with_KEGG_decoder   = mags_KO_annots_with_KEGG_decoder_res

        assembly_processing_overview_table = assembly_processing_overview_table_res
        failed_assemblies                  = failed_assemblies_res
        metadata                           = metadata_res

}

output {

    // ------  Inputs
    assay_table{
        path "${params.genelab_dir}"
    }
    zip{
        path "${params.genelab_dir}"
     }
     runsheet{
        path "${params.genelab_dir}"
     }
    
     cat_reads{
        path "${params.merged_dir}/Fastq/"
     }
    cat_dir_reads{
        path "${params.merged_dir}/Fastq/"
    }
    // Raw
    raw_qc{
        path params.technology == "illumina" ? "${params.merged_dir}/FastQC/" : "${params.merged_dir}/NanoPlots/"
    }
    raw_multiqc{
        path "${params.merged_dir}/MultiQC_Reports/"
    }
    zip_raw_multiqc{
        path "${params.merged_dir}/MultiQC_Reports/"
    }
    // Filtered
    fastp_reads{
        path "${params.filtered_dir}/Fastq/Fastp_temp/"  // first trimm
    }
    fastp_log{
        path "${params.logs_dir}/Fastp_temp/"
    }
    filtered_reads{
        path params.technology == "illumina" ? "${params.filtered_dir}/Fastq/Fastp/" : "${params.filtered_dir}/Fastq/"
    }
    filtered_log{
        path params.technology == "illumina" ? "${params.logs_dir}/Fastp/" : "${params.logs_dir}/Filtlong/"
    }
    filtered_qc{
        path params.technology == "illumina" ? "${params.filtered_dir}/FastQC/" : "${params.filtered_dir}/NanoPlots/"
    }
    filtered_multiqc{
        path "${params.filtered_dir}/MultiQC_Reports/"
    }
    zip_filtered_multiqc{
        path "${params.filtered_dir}/MultiQC_Reports/"
    }
    // Trimmed
    trimmed_reads{
        path "${params.trimmed_dir}/Fastq/"
    }
    trimmed_log{
        path "${params.logs_dir}/PoreChop/"
    }
    trimmed_qc{
        path "${params.trimmed_dir}/NanoPlots/"
    }
    trimmed_multiqc{
        path "${params.trimmed_dir}/MultiQC_Reports/"
    }
    zip_trimmed_multiqc{
        path "${params.trimmed_dir}/MultiQC_Reports/"
    }
    // Human reads removed
    nohum_reads{
        path "${params.human_removed_dir}/Fastq/"
    }
    nohum_qc{
        path "${params.human_removed_dir}/NanoPlots/"
    }
    nohum_multiqc{
        path "${params.human_removed_dir}/MultiQC_Reports/"
    }
    zip_nohum_multiqc{
        path "${params.human_removed_dir}/MultiQC_Reports/"
    }
    // Blank removed
    blank_removed_log{
        path "${params.decontaminated_dir}/Logs/"
    }
    blank_removed_reads{
        path "${params.decontaminated_dir}/Fastq/"
    }
    noblank_qc{
        path params.technology == "illumina" ? "${params.decontaminated_dir}/FastQC/" : "${params.decontaminated_dir}/NanoPlots/"
    }
    noblank_multiqc{
        path "${params.decontaminated_dir}/MultiQC_Reports/"
    }
    zip_noblank_multiqc{
        path "${params.decontaminated_dir}/MultiQC_Reports/"
    }
    // Host removed
    host_db{
        path "Reference_DBs/"
    }
    nohost_reads{
        path "${params.host_removed_dir}/Fastq/"
    }
    nohost_qc{
        path "${params.host_removed_dir}/NanoPlots/"
    }
    nohost_multiqc{
        path "${params.host_removed_dir}/MultiQC_Reports/"
    }
    zip_nohost_multiqc{
        path "${params.host_removed_dir}/MultiQC_Reports/"
    }
        
    // -------------------- Read-based Analysis Outputs
    // Kraken2
    kraken2_db{
        path "Reference_DBs/"
        }
    kraken2_multiqc_html{
        path "${params.read_based_dir}/Kraken2_Outputs/MultiQC_Reports/"
        }
    kraken2_multiqc_data{
        path "${params.read_based_dir}/Kraken2_Outputs/MultiQC_Reports/"
        }
    kraken2_krona_report{
        path "${params.read_based_dir}/Kraken2_Outputs/Krona_Reports/"
        }
    unfiltered_kraken2_table{
        path "${params.read_based_dir}/Kraken2_Outputs/Count_Tables/"
        }
    unfiltered_kraken2_barplot{
        path "${params.read_based_dir}/Kraken2_Outputs/Barplots/"
        }
    unfiltered_kraken2_html{
        path "${params.read_based_dir}/Kraken2_Outputs/Barplots/"
        }
    filtered_kraken2_table{
        path "${params.read_based_dir}/Kraken2_Outputs/Count_Tables/"
        }
    filtered_kraken2_barplot{
        path "${params.read_based_dir}/Kraken2_Outputs/Barplots/"
        }
    filtered_kraken2_html{
        path "${params.read_based_dir}/Kraken2_Outputs/Barplots/"
        }
    decontam_kraken2_table{
        path "${params.read_based_dir}/Kraken2_Outputs/Count_Tables/"
        }
    decontam_kraken2_result{
        path "${params.read_based_dir}/Kraken2_Outputs/Count_Tables/"
        }
    decontam_kraken2_fail{
        path "${params.read_based_dir}/Kraken2_Outputs/Count_Tables/"
        }
    decontam_kraken2_barplot{
        path "${params.read_based_dir}/Kraken2_Outputs/Barplots/"
        }
    decontam_kraken2_html{
        path "${params.read_based_dir}/Kraken2_Outputs/Barplots/"
        }
    // Kaiju
    kaiju_db{
        path "Reference_DBs/"
        }
    kaiju_krona_report{
        path "${params.read_based_dir}/Kaiju_Outputs/Krona_Reports/"
        }
    unfiltered_kaiju_table{
        path "${params.read_based_dir}/Kaiju_Outputs/Count_Tables/"
        }
    unfiltered_kaiju_barplot{
        path "${params.read_based_dir}/Kaiju_Outputs/Barplots/"
        }
    unfiltered_kaiju_html{
        path "${params.read_based_dir}/Kaiju_Outputs/Barplots/"
        }
    filtered_kaiju_table{
        path "${params.read_based_dir}/Kaiju_Outputs/Count_Tables/"
        }
    filtered_kaiju_barplot{
        path "${params.read_based_dir}/Kaiju_Outputs/Barplots/"
        }
    filtered_kaiju_html{
        path "${params.read_based_dir}/Kaiju_Outputs/Barplots/"
        }
    decontam_kaiju_table{
        path "${params.read_based_dir}/Kaiju_Outputs/Count_Tables/"
        }
    decontam_kaiju_result{
        path "${params.read_based_dir}/Kaiju_Outputs/Count_Tables/"
        }
    decontam_kaiju_fail{
        path "${params.read_based_dir}/Kaiju_Outputs/Count_Tables/"
        }
    decontam_kaiju_barplot{
        path "${params.read_based_dir}/Kaiju_Outputs/Barplots/"
        }
    decontam_kaiju_html{
        path "${params.read_based_dir}/Kaiju_Outputs/Barplots/"
        }
    // -------------- HUMAnN
    chocophlan_db{
        path "Reference_DBs/"
        }
    uniref_db{
        path "Reference_DBs/"
        }
    metaphlan_db {
        path "Reference_DBs/"
        }
    // Metaphlan taxonomy
    metaphlan_taxonomy{
        path "${params.read_based_dir}/Metaphlan_Outputs/Count_Tables/"
        } // metaphlan raw taxonomy
    metaphlan_krona_report{
        path "${params.read_based_dir}/Metaphlan_Outputs/Krona_Reports/"
        } 
    unfiltered_metaphlan_table{
        path "${params.read_based_dir}/Metaphlan_Outputs/Count_Tables/"
        } 
    unfiltered_metaphlan_barplot{
        path "${params.read_based_dir}/Metaphlan_Outputs/Barplots/"
        }
    unfiltered_metaphlan_html{
        path "${params.read_based_dir}/Metaphlan_Outputs/Barplots/"
        }
    filtered_metaphlan_table{
        path "${params.read_based_dir}/Metaphlan_Outputs/Count_Tables/"
        }
    filtered_metaphlan_barplot{
        path "${params.read_based_dir}/Metaphlan_Outputs/Barplots/"
        }
    filtered_metaphlan_html{
        path "${params.read_based_dir}/Metaphlan_Outputs/Barplots/"
        }
    decontam_metaphlan_table{
        path "${params.read_based_dir}/Metaphlan_Outputs/Count_Tables/"
        }
    decontam_metaphlan_result{
        path "${params.read_based_dir}/Metaphlan_Outputs/Count_Tables/"
        }
    decontam_metaphlan_fail{
        path "${params.read_based_dir}/Metaphlan_Outputs/Count_Tables/"
        }
    decontam_metaphlan_barplot{
        path "${params.read_based_dir}/Metaphlan_Outputs/Barplots/"
        }
    decontam_metaphlan_html{
        path "${params.read_based_dir}/Metaphlan_Outputs/Barplots/"
        }

    // ------------- Functions
    // Uniref gene families
    gene_families{
        path "${params.read_based_dir}/Humann_Outputs/Gene_Families/"
        }
    unfiltered_uniref_table{
        path "${params.read_based_dir}/Humann_Outputs/Gene_Families/"
        }
    unfiltered_uniref_heatmap{
        path "${params.read_based_dir}/Humann_Outputs/Gene_Families/"
        }
    filtered_uniref_table{
        path "${params.read_based_dir}/Humann_Outputs/Gene_Families/"
        }
    filtered_uniref_heatmap{
        path "${params.read_based_dir}/Humann_Outputs/Gene_Families/"
        }
    decontam_uniref_table{
        path "${params.read_based_dir}/Humann_Outputs/Gene_Families/"
        }
    decontam_uniref_result{
        path "${params.read_based_dir}/Humann_Outputs/Gene_Families/"
        }
    decontam_uniref_fail{
        path "${params.read_based_dir}/Humann_Outputs/Gene_Families/"
        }
    decontam_uniref_heatmap{
        path "${params.read_based_dir}/Humann_Outputs/Gene_Families/"
        }
    // KEGG Orthology (KO) table
    ko_table{
        path "${params.read_based_dir}/Humann_Outputs/Gene_Families/"
        }
    unfiltered_ko_table{
        path "${params.read_based_dir}/Humann_Outputs/Gene_Families/"
        }
    unfiltered_ko_heatmap{
        path "${params.read_based_dir}/Humann_Outputs/Gene_Families/"
        }
    filtered_ko_table{
        path "${params.read_based_dir}/Humann_Outputs/Gene_Families/"
        }
    filtered_ko_heatmap{
        path "${params.read_based_dir}/Humann_Outputs/Gene_Families/"
        }
    decontam_ko_table{
        path "${params.read_based_dir}/Humann_Outputs/Gene_Families/"
        }
    decontam_ko_result{
        path "${params.read_based_dir}/Humann_Outputs/Gene_Families/"
        }
    decontam_ko_fail{
        path "${params.read_based_dir}/Humann_Outputs/Gene_Families/"
        }
    decontam_ko_heatmap{
        path "${params.read_based_dir}/Humann_Outputs/Gene_Families/"
        }
    // Pathway abundances
    path_abundances{
        path "${params.read_based_dir}/Humann_Outputs/Pathway_Abundances/"
        }
    unfiltered_path_table{
        path "${params.read_based_dir}/Humann_Outputs/Pathway_Abundances/"
        }
    unfiltered_path_heatmap{
        path "${params.read_based_dir}/Humann_Outputs/Pathway_Abundances/"
        }
    filtered_path_table{
        path "${params.read_based_dir}/Humann_Outputs/Pathway_Abundances/"
        }
    filtered_path_heatmap{
        path "${params.read_based_dir}/Humann_Outputs/Pathway_Abundances/"
        }
    decontam_path_table{
        path "${params.read_based_dir}/Humann_Outputs/Pathway_Abundances/"
        }
    decontam_path_result{
        path "${params.read_based_dir}/Humann_Outputs/Pathway_Abundances/"
        }
    decontam_path_fail{
        path "${params.read_based_dir}/Humann_Outputs/Pathway_Abundances/"
        }
    decontam_path_heatmap{
        path "${params.read_based_dir}/Humann_Outputs/Pathway_Abundances/"
        }

    // -------------------- Assembly-based Analysis Outputs
    // Databases
    kofam_db{
        path "Reference_DBs/"
        }
    cat_db{
        path "Reference_DBs/"
        }
    gtdbk_db{
        path "Reference_DBs/"
        }

    assembly{
        path "${params.assembly_based_dir}/assemblies/"
        }
    assembly_log{
        path params.technology == "illumina" ? "${params.logs_dir}/Megahit/" : "${params.logs_dir}/Medaka/"
        }
    assembly_summary{
        path "${params.assembly_based_dir}/assemblies/"
        }

    mapping_info{
        path "${params.assembly_based_dir}/read-mapping/"
       }
    bam{
        path "${params.assembly_based_dir}/read-mapping/"
       }
    coverage{
        path "${params.assembly_based_dir}/read-mapping/"
       }

    genes_gff{
        path "${params.assembly_based_dir}/predicted-genes/"
       }
    genes_aa_and_nt{
        path "${params.assembly_based_dir}/predicted-genes/"
       } // amino acid and nucleotide sequences
    annotation{
        path "${params.assembly_based_dir}/annotation-and-taxonomy/"
       }
    cat_taxonomy{
        path "${params.assembly_based_dir}/annotation-and-taxonomy/"
       }

    gene_tax_and_cov{
        path "${params.assembly_based_dir}/annotation-and-taxonomy/"
       }
    contig_tax_and_cov{
        path "${params.assembly_based_dir}/annotation-and-taxonomy/"
       }
    // Gene-level taxonomy tables and heatmaps
    raw_gene_taxonomy{
        path "${params.assembly_based_dir}/combined-outputs/Gene-level/Taxonomy/"
       }
    norm_gene_taxonomy{
        path "${params.assembly_based_dir}/combined-outputs/Gene-level/Taxonomy/"
       }
    unfiltered_gene_taxonomy_table{
        path "${params.assembly_based_dir}/combined-outputs/Gene-level/Taxonomy/"
      }
    unfiltered_gene_taxonomy_heatmap{
        path "${params.assembly_based_dir}/combined-outputs/Gene-level/Taxonomy/"
      }
    filtered_gene_taxonomy_table{
        path "${params.assembly_based_dir}/combined-outputs/Gene-level/Taxonomy/"
      }
    filtered_gene_taxonomy_heatmap{
        path "${params.assembly_based_dir}/combined-outputs/Gene-level/Taxonomy/"
    }
    decontam_gene_taxonomy_table{
        path "${params.assembly_based_dir}/combined-outputs/Gene-level/Taxonomy/"
    }
    decontam_gene_taxonomy_result{
        path "${params.assembly_based_dir}/combined-outputs/Gene-level/Taxonomy/"
    }
    decontam_gene_taxonomy_fail{
        path "${params.assembly_based_dir}/combined-outputs/Gene-level/Taxonomy/"
    }
    decontam_gene_taxonomy_heatmap{
        path "${params.assembly_based_dir}/combined-outputs/Gene-level/Taxonomy/"
    }
    // Gene-level function tables and heatmaps
    raw_gene_function{
        path "${params.assembly_based_dir}/combined-outputs/Gene-level/KO/"
    }
    norm_gene_function{
        path "${params.assembly_based_dir}/combined-outputs/Gene-level/KO/"
    }
    unfiltered_gene_function_table{
        path "${params.assembly_based_dir}/combined-outputs/Gene-level/KO/"
    }
    unfiltered_gene_function_heatmap{
        path "${params.assembly_based_dir}/combined-outputs/Gene-level/KO/"
    }
    filtered_gene_function_table{
        path "${params.assembly_based_dir}/combined-outputs/Gene-level/KO/"
    }
    filtered_gene_function_heatmap{
        path "${params.assembly_based_dir}/combined-outputs/Gene-level/KO/"
    }
    decontam_gene_function_table{
        path "${params.assembly_based_dir}/combined-outputs/Gene-level/KO/"
    }
    decontam_gene_function_result{
        path "${params.assembly_based_dir}/combined-outputs/Gene-level/KO/"
    }
    decontam_gene_function_fail{
        path "${params.assembly_based_dir}/combined-outputs/Gene-level/KO/"
    }
    decontam_gene_function_heatmap{
        path "${params.assembly_based_dir}/combined-outputs/Gene-level/KO/"
    }
    // Contig-level taxonomy tables and heatmaps
    raw_contig_taxonomy{
        path "${params.assembly_based_dir}/combined-outputs/Contig-level/Taxonomy/"
    }
    norm_contig_taxonomy{
        path "${params.assembly_based_dir}/combined-outputs/Contig-level/Taxonomy/"
    }
    unfiltered_contig_taxonomy_table{
        path "${params.assembly_based_dir}/combined-outputs/Contig-level/Taxonomy/"
    }
    unfiltered_contig_taxonomy_heatmap{
        path "${params.assembly_based_dir}/combined-outputs/Contig-level/Taxonomy/"
    }
    filtered_contig_taxonomy_table{
        path "${params.assembly_based_dir}/combined-outputs/Contig-level/Taxonomy/"
    }
    filtered_contig_taxonomy_heatmap{
        path "${params.assembly_based_dir}/combined-outputs/Contig-level/Taxonomy/"
    }
    decontam_contig_taxonomy_table{
        path "${params.assembly_based_dir}/combined-outputs/Contig-level/Taxonomy/"
    }
    decontam_contig_taxonomy_result{
        path "${params.assembly_based_dir}/combined-outputs/Contig-level/Taxonomy/"
    }
    decontam_contig_taxonomy_fail{
        path "${params.assembly_based_dir}/combined-outputs/Contig-level/Taxonomy/"
    }
    decontam_contig_taxonomy_heatmap{
        path "${params.assembly_based_dir}/combined-outputs/Contig-level/Taxonomy/"
    }
    assembly_depth{
        path "${params.assembly_based_dir}/read-mapping/"
    }

    // Binning results and summaries
    bins{
        path "${params.assembly_based_dir}/bins/"
    } // zipped bins
    bins_summary{
        path "${params.assembly_based_dir}/bins/"
    }
    bins_checkm_results{
        path "${params.assembly_based_dir}/bins/"
    }
    bins_overview_table{
        path "${params.assembly_based_dir}/bins/"
    }
    // MAG-level summaries and annotations
    mags{
        path "${params.assembly_based_dir}/MAGs/"
    } // zipped MAGs
    mags_summary{
        path "${params.assembly_based_dir}/MAGs/"
    }
    mags_overview_table{
        path "${params.assembly_based_dir}/MAGs/"
    }
    mags_level_KO_annotations{
        path "${params.assembly_based_dir}/MAGs/"
    }
    mags_KO_annots_with_KEGG_decoder{
        path "${params.assembly_based_dir}/MAGs/"
    }

    assembly_processing_overview_table {
        path "${params.assembly_based_dir}"
    }
    failed_assemblies {
        path "${params.assembly_based_dir}/assemblies/"
    }
    metadata {
        path "${params.metadata_dir}"
    }
}
