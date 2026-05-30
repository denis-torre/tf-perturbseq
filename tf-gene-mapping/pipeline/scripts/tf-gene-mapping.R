#################################################################
#################################################################
############### TF-gene mapping - R Support #################
#################################################################
#################################################################

#############################################
########## 1. Load libraries
#############################################
##### 1. General support #####
suppressPackageStartupMessages(require(data.table))
suppressPackageStartupMessages(require(dplyr))
suppressPackageStartupMessages(require(tibble))
suppressPackageStartupMessages(require(glue))
suppressPackageStartupMessages(require(tidyr))

##### 2. Other libraries #####

#######################################################
#######################################################
########## S1. 
#######################################################
#######################################################

#############################################
########## 1. 
#############################################

get_cage_promoters <- function(infiles, outfile) {

    # Library
    library(GenomicRanges)

    # Read promoters
    promoter_ranges <- rtracklayer::import(infiles[1])

    # # If it's GENCODE, remove 'chr' prefix
    # if (grepl('gencode', infiles[1])) {
    #     seqlevels(promoter_ranges) <- gsub('chr', '', gsub('chrM', 'chrMT', seqlevels(promoter_ranges)))
    # }

    # Read CAGE peaks
    cage_ranges <- fread(infiles[2]) %>%
        select('seqnames' = V1, 'start' = V2, 'end' = V3, 'name' = V4, 'score' = V7, 'strand' = V6) %>%
        mutate(seqnames=gsub('chr', '', gsub('chrM', 'chrMT', seqnames))) %>%
        makeGRangesFromDataFrame(., keep.extra.columns = TRUE)

    # Find closest CAGE peak for each promoter
    closest_matches <- distanceToNearest(promoter_ranges, cage_ranges, ignore.strand=FALSE)

    # Merge and fix
    merged_dataframe <- closest_matches %>% 
        as.data.frame %>%
        mutate(
            promoter_seqnames = as.character(seqnames(promoter_ranges))[queryHits],
            promoter_start = start(promoter_ranges)[queryHits],
            promoter_end = end(promoter_ranges)[queryHits],
            promoter_name = promoter_ranges$name[queryHits],
            promoter_strand = as.character(strand(promoter_ranges)[queryHits]),
            cage_start = start(cage_ranges)[subjectHits],
            cage_end = end(cage_ranges)[subjectHits],
            cage_name = cage_ranges$name[subjectHits],
            cage_strand = as.character(strand(cage_ranges)[subjectHits]),
            cage_score = score(cage_ranges)[subjectHits]
        ) %>% select(all_of(starts_with('promoter_')), all_of(starts_with('cage_')), distance)
        
    # First, filter promoters within 100 bp of a CAGE peak
    # Then, for each gene and CAGE peak, select the closest promoter (one CAGE peak can link to multiple genes, and one gene can have multiple promoters)
    # This ensures that no more than one promoter is picked per CAGE peak per gene, collapsing nearby promoters
    # At the same time, if a gene has multiple CAGE peaks nearby, it can still have multiple promoters linked
    # I am keeping the CAGE score too, so I can also select the highest scoring promoter if needed later
    result_dataframe <- merged_dataframe %>%
        mutate(gene_id=gsub('(.*)_promoter.*', '\\1', promoter_name)) %>%
        filter(distance<100) %>%
        group_by(gene_id, cage_name) %>%
        arrange(distance, ifelse(promoter_strand == '+', promoter_start, -promoter_start)) %>%
        mutate(promoter_rank = row_number()) %>%
        filter(promoter_rank == 1)

    # Write
    fwrite(result_dataframe, file=outfile, sep='\t')
}

#############################################
########## 2. ATAC
#############################################

find_accessible_promoters <- function(infiles, outfile) {

    # Library
    library(GenomicRanges)

    # Read ATAC-Seq peaks
    peak_ranges <- rtracklayer::import(infiles[1])

    # Extract summit coordinates and create new GRanges
    summit_ranges <- GRanges(
        seqnames = seqnames(peak_ranges),
        ranges = IRanges(start = start(peak_ranges) + peak_ranges$peak, width = 1)
    )
    names(summit_ranges) <- paste0('summit_', seq_len(length(summit_ranges)))

    # Read promoters
    promoter_ranges <- rtracklayer::import(infiles[2])

    # # If it's GENCODE, remove 'chr' prefix
    # if (grepl('gencode', infiles[2])) {
    #     seqlevels(promoter_ranges) <- gsub('chr', '', gsub('chrM', 'chrMT', seqlevels(promoter_ranges)))
    # }

    # Filter promoters that fall entirely within ATAC-seq peaks
    overlaps <- findOverlaps(promoter_ranges, peak_ranges, type="within")
    filtered_promoter_ranges <- promoter_ranges[queryHits(overlaps)]

    # Find closest summit for each filtered promoter
    closest_matches <- distanceToNearest(filtered_promoter_ranges, summit_ranges, ignore.strand=TRUE)

    # Merge and fix
    merged_dataframe <- closest_matches %>% 
        as.data.frame %>%
        mutate(
            promoter_seqnames = as.character(seqnames(filtered_promoter_ranges))[queryHits],
            promoter_start = start(filtered_promoter_ranges)[queryHits],
            promoter_end = end(filtered_promoter_ranges)[queryHits],
            promoter_name = filtered_promoter_ranges$name[queryHits],
            promoter_strand = as.character(strand(filtered_promoter_ranges)[queryHits]),
            summit_name = names(summit_ranges)[subjectHits],
            summit_start = start(summit_ranges)[subjectHits],
            summit_end = end(summit_ranges)[subjectHits]
        ) %>% select(all_of(starts_with('promoter_')), all_of(starts_with('summit_')), distance)

    # Filter - for each gene and peak, take the closest to the summit 
    result_dataframe <- merged_dataframe %>%
        mutate(gene_id=gsub('(.*?)\\..*', '\\1', gsub('(.*)_promoter.*', '\\1', promoter_name))) %>%
        group_by(gene_id, summit_name) %>%
        slice_min(order_by = distance, n = 1, with_ties = FALSE)

    # Write
    fwrite(result_dataframe, outfile, sep='\t')

}

#############################################
########## . 
#############################################

run_proactiv <- function(infiles, outfile) {

    # Library
    library(proActiv)
    library(GenomicRanges)
    library(GenomicFeatures)

    ### TxDB
    # FIles
    gtf_file <- infiles[grepl('gtf', infiles)]

    # Get GTF
    gtf_ranges <- rtracklayer::import(gtf_file)

    # Only select gene, transcript and exon types
    gtf_ranges <- gtf_ranges[gtf_ranges$type %in% c('gene', 'transcript', 'exon')]

    # # If it's GENCODE, remove 'chr' prefix
    # if (grepl('gencode', infiles[1])) {
    #     seqlevels(gtf_ranges) <- gsub('chr', '', gsub('chrM', 'chrMT', seqlevels(gtf_ranges)))
    # }

    # Annotate promoters
    gtf_txdb <- makeTxDbFromGRanges(gtf_ranges)
    promoter_annotation <- preparePromoterAnnotation(txdb = gtf_txdb, species = 'Homo_sapiens')

    ### Junctions
    # Split infiles
    sj_files <- infiles[grepl('SJ.out.tab', infiles)]

    # Add names
    names(sj_files) <- gsub('.*/(.*?)-.-.*SJ.out.tab', '\\1', sj_files)

    # Run
    proactiv_results <- proActiv(files = sj_files, promoterAnnotation = promoter_annotation, condition = names(sj_files))

    # Filter
    filtered_proactiv_results <- proactiv_results[complete.cases(assays(proactiv_results)$promoterCounts),]

    # Get results
    result_dataframe <- as.data.frame(rowData(filtered_proactiv_results)) #%>% 
        # left_join(alternativePromoters %>% bind_rows, by=c('promoterId', 'geneId'))

    # Write
    fwrite(result_dataframe, outfile)

}

#############################################
########## 3.2 Filter proActiv promoters
#############################################

filter_proactiv_promoters <- function(infiles, outfile) {
    
    # Read
    proactiv_dataframe <- fread(infiles[1])

    # Read gene names
    gene_dataframe <- fread(infiles[2]) %>% select(gene_id, gene_name) %>% distinct

    # Get activity threshold
    minimum_promoter_activity <- 1

    # Filter
    result_dataframe <- proactiv_dataframe %>%
        group_by(geneId) %>%
        mutate(nr_promoters=n()) %>%
        ungroup %>%
        filter(!(internalPromoter & nr_promoters>1)) %>% # if there are multiple promoters for a gene, remove internal promoters - sometimes they're misannotated
        mutate(gene_id=gsub('(.*?)\\..*', '\\1', geneId)) %>%
        left_join(gene_dataframe, by='gene_id') %>%
        select(gene_id, gene_name, seqnames, start, strand, all_of(contains('mean')), -all_of(contains('gene.mean'))) %>%
        pivot_longer(-c(gene_id, gene_name, seqnames, start, strand), names_to='condition', values_to='promoter_activity') %>%
        filter(promoter_activity>minimum_promoter_activity) %>%
        group_by(gene_id, gene_name, seqnames, start, strand) %>%
        summarize(nr_active_conditions=n_distinct(condition), active_conditions=paste0(sort(unique(condition)), collapse=','), .groups='drop')

    # Write
    fwrite(result_dataframe, outfile, sep='\t')

}

#############################################
########## 5. Salmon promoters
#############################################

get_salmon_promoters <- function(infiles, outfile) {

    # Library
    suppressPackageStartupMessages(require(AnnotationHub))
    suppressPackageStartupMessages(require(ensembldb))

    # Split infiles
    salmon_infiles <- infiles[grepl('quant.sf', infiles)]
    gtf_file <- infiles[grepl('gtf', infiles)]

    # Read Salmon quantification
    count_dataframe <- lapply(salmon_infiles, function(x) {
        fread(x) %>% mutate(sample=gsub('.*/(.*)/quant.sf', '\\1', x), timepoint=gsub('(.*)_.', '\\1', sample))
    }) %>% bind_rows %>% mutate(transcript_id=gsub('(.*)\\..*', '\\1', Name))

    # Read GTF
    gtf_dataframe <- rtracklayer::readGFF(gtf_file)

    # Get TSS
    tss_dataframe <- gtf_dataframe %>% 
        dplyr::filter(type=='transcript') %>% 
        mutate(tss=ifelse(strand=='+', start, end)) %>%
        dplyr::select(seqid, tss, strand, gene_id, transcript_id)

    # Merge and count - keep samples separate
    merged_dataframe <- count_dataframe %>%
        inner_join(tss_dataframe, by='transcript_id') %>%
        group_by(sample, timepoint, gene_id, seqid, tss, strand) %>% 
        summarize(total_reads=sum(NumReads), .groups='drop') %>%
        arrange(gene_id, -total_reads) %>%
        group_by(sample, gene_id) %>% 
        mutate(promoter_rank=1:n(), read_pct=total_reads/sum(total_reads)*100)

    # Take the average promoter usage at the timepoint level
    average_dataframe <- merged_dataframe %>% 
        dplyr::filter(total_reads >= 10) %>% # require at least 10 counts to remove lowly expressed genes
        group_by(timepoint, gene_id, seqid, tss, strand) %>% 
        summarize(mean_read_pct=mean(read_pct), nr_samples=n(), .groups='drop') %>%
        dplyr::filter(nr_samples >= 2) %>% # require at least 2 samples per timepoint
        arrange(gene_id, -mean_read_pct) %>%
        group_by(timepoint, gene_id) %>% 
        mutate(promoter_rank=1:n())

    # List all robust promoters per gene - keep TSSs with >=50% usage in at least 2 timepoints
    result_dataframe <- average_dataframe %>%
        group_by(gene_id, seqid, tss, strand) %>%
        summarize(
            nr_timepoints=n(),
            nr_timepoints_above_50=sum(mean_read_pct >= 50),
            mean_pct=mean(mean_read_pct),
            min_pct=min(mean_read_pct),
            max_pct=max(mean_read_pct),
            .groups='drop'
        ) %>%
        dplyr::filter(nr_timepoints_above_50 >= 2) %>%
        arrange(gene_id, desc(nr_timepoints_above_50), desc(mean_pct), desc(max_pct)) %>%
        dplyr::select(
            gene_id,
            promoter_seqnames=seqid,
            promoter_start=tss,
            promoter_strand=strand,
            nr_timepoints,
            nr_timepoints_above_50,
            mean_pct,
            min_pct,
            max_pct
        )
    # Write
    fwrite(result_dataframe, outfile, sep='\t')

}

#############################################
########## . 
#############################################

merge_all_promoters <- function(infiles, outfile) {

    # Read CAGE
    print("Loading CAGE best promoters...")
    cage_dataframe <- fread(infiles[grepl('cage_best_promoters', infiles)]) %>%
        mutate(gene_id=gsub('(.*?)\\..*', '\\1', gene_id)) %>%
        select(gene_id, promoter_seqnames, promoter_start, promoter_strand) %>%
        distinct %>%
        mutate(promoter_source='cage')
    print("CAGE promoters loaded successfully")

    # Fix ATAC-Seq file timepoint names
    print("Processing ATAC-Seq file timepoint names...")
    atacseq_infiles <- infiles[grepl('accessible_promoters', infiles)]
    names(atacseq_infiles) <- gsub('(.*?h).*', '\\1', gsub('ES', 'ES_0h', basename(atacseq_infiles)))
    atacseq_infiles <- atacseq_infiles[c('DE_72h','ES_0h', 'DE_60h', 'DE_48h', 'DE_36h', 'DE_24h', 'DE_12h')]
    names(atacseq_infiles) <- paste0('atacseq_', names(atacseq_infiles))
    print("ATAC-Seq timepoint names processed")

    # Read accessible promoters
    print("Loading ATAC-Seq accessible promoters...")
    atacseq_dataframes <- sapply(names(atacseq_infiles), function(x) {
        fread(atacseq_infiles[[x]]) #%>% select(gene_id, promoter_seqnames, promoter_start, promoter_strand) %>% mutate(promoter_source=x)
    }, simplify=FALSE)
    print("ATAC-Seq promoters loaded successfully")

    # Read proactiv
    print("Loading PROACTIV filtered promoters...")
    proactiv_dataframe <- fread(infiles[grepl('proactiv_filtered_promoters', infiles)]) %>%
        mutate(promoter_seqnames=gsub('chr', '', seqnames)) %>%
        select(gene_id, promoter_seqnames, promoter_start=start, promoter_strand=strand) %>%
        distinct %>%
        mutate(promoter_source='proactiv')
    print("PROACTIV promoters loaded successfully")

    # Read Salmon promoters
    print("Loading Salmon promoters...")
    salmon_dataframe <- fread(infiles[grepl('salmon', infiles)])
    print("Salmon promoters loaded successfully")

    # Create ranked list of promoter sources
    print("Creating ranked promoter source list...")
    promoter_sources <- c(
        list('cage'=cage_dataframe),
        atacseq_dataframes,
        list('proactiv'=proactiv_dataframe),
        list('salmon'=salmon_dataframe)
    )
    print("Promoter source list created")

    # Initialize genelist
    genes_with_promoters <- c()

    # Initialize promoter dataframe
    dataframe_list <- list()

    # Loop through ranked promoter sources, pick promoters from each one, and then continue for all other missing genes, until I exhaust the list
    print("Merging promoters by ranked sources...")
    for (promoter_source in names(promoter_sources)) {

        # Get dataframe, normalize to common schema, and tag source
        # Strip Ensembl version suffix before deduplication so keys match across sources
        selected_promoter_dataframe <- promoter_sources[[promoter_source]] %>%
            mutate(gene_id = gsub('(.*?)\\..*', '\\1', gene_id), promoter_source = promoter_source) %>%
            filter(!gene_id %in% genes_with_promoters) %>%
            select(gene_id, promoter_seqnames, promoter_start, promoter_strand, promoter_source) %>%
            distinct()

        # Append
        dataframe_list[[length(dataframe_list)+1]] <- selected_promoter_dataframe

        # Add all genes with promoters from the current round
        genes_with_promoters <- c(genes_with_promoters, selected_promoter_dataframe$gene_id)

    }
    print("Promoter merging complete")

    # Merge
    print("Combining all promoter dataframes...")
    result_dataframe <- dataframe_list %>% bind_rows
    print("Dataframes combined successfully")

    # Write
    print(paste("Writing results to", outfile))
    fwrite(result_dataframe, file=outfile, sep='\t')
    print("Results written successfully")

}


#############################################
########## . 
#############################################

get_tss_ranges <- function(infiles, outfileRoot) {

    # Library
    library(GenomicRanges)
    library(GenomeInfoDb)

    # Read gene names
    gene_dataframe <- fread(infiles[2])

    # Read
    promoter_dataframe <- fread(infiles[1]) %>%
        arrange(promoter_seqnames, promoter_start) %>%
        left_join(gene_dataframe, by='gene_id') %>%
        mutate(gene_name=ifelse(is.na(gene_name), gene_id, gene_name)) %>%
        group_by(gene_id, gene_name) %>% 
        mutate(promoter_number=1:n(), promoter_name=glue('{gene_id}_{gene_name}_promoter_{promoter_number}'))

    # Conver to ranges
    promoter_ranges <- makeGRangesFromDataFrame(promoter_dataframe, 
        seqnames.field = "promoter_seqnames",
        start.field = "promoter_start",
        end.field = "promoter_start"
    )
    names(promoter_ranges) <- promoter_dataframe$promoter_name

    # Add seqinfo (chromosome lengths) for hg38/GRCh38
    seqlevelsStyle(promoter_ranges) <- "UCSC"  # Convert to UCSC style first
    seqinfo(promoter_ranges) <- seqinfo(BSgenome.Hsapiens.UCSC.hg38::BSgenome.Hsapiens.UCSC.hg38)[seqlevels(promoter_ranges)]
    # seqlevelsStyle(promoter_ranges) <- "Ensembl"  # Convert back to Ensembl style
    new_names <- gsub('^chrM$', 'MT', gsub('^chr', '', seqlevels(promoter_ranges)))
    seqlevels(promoter_ranges) <- new_names

    # Set distance parameters
    proximal_distance <- 1000
    distal_distance <- 10000

    # Create proximal TSS ranges (±proximal_distance from promoter)
    proximal_tss_ranges <- promoters(promoter_ranges, upstream = proximal_distance, downstream = proximal_distance)
    seqinfo(proximal_tss_ranges) <- seqinfo(promoter_ranges)
    proximal_tss_ranges <- trim(proximal_tss_ranges)
    names(proximal_tss_ranges) <- paste0(names(proximal_tss_ranges), '_proximal')

    # Create distal-only ranges (proximal to distal distance, excluding proximal)
    # Split into left and right flanking regions

    # Left distal: -distal_distance to -proximal_distance
    left_distal <- GRanges(
        seqnames = seqnames(promoter_ranges),
        ranges = IRanges(
            start = pmax(1, start(promoter_ranges) - distal_distance),
            end = pmax(1, start(promoter_ranges) - proximal_distance)
        ),
        seqinfo = seqinfo(promoter_ranges)
    )
    names(left_distal) <- paste0(names(promoter_ranges), '_distal_left')

    # Right distal: +proximal_distance to +distal_distance
    right_distal <- GRanges(
        seqnames = seqnames(promoter_ranges),
        ranges = IRanges(
            start = start(promoter_ranges) + proximal_distance,
            end = start(promoter_ranges) + distal_distance
        ),
        seqinfo = seqinfo(promoter_ranges)
    )
    names(right_distal) <- paste0(names(promoter_ranges), '_distal_right')

    # Combine into single GRanges object
    distal_only_ranges <- c(left_distal, right_distal) %>% trim

    # Save results
    results_list <- list(
        'proximal' = proximal_tss_ranges,
        'distal' = distal_only_ranges,
        'at_tss' = promoter_ranges
    )

    # Loop
    for (range_type in names(results_list)) {

        # Get outfile
        outfile <- glue(outfileRoot)

        # Write
        rtracklayer::export(results_list[[range_type]], outfile)

    }

}

#############################################
########## 7. Gene and TSS tables
#############################################

make_gene_tables <- function(infiles, outfile) {

    # Read merged promoters (one row per gene-TSS, from ranked source selection)
    promoters_dataframe <- fread(infiles[1])

    # Read gene annotation
    gene_names_dataframe <- fread(infiles[2])

    # Build gene table: one row per gene (PK = gene_id)
    gene_table_dataframe <- promoters_dataframe %>%
        distinct(gene_id) %>%
        left_join(gene_names_dataframe, by='gene_id') %>%
        arrange(gene_id)

    # Build gene TSS table: one row per TSS (PK = tss_id, FK = gene_id)
    chr_levels <- c(as.character(1:22), 'X', 'Y', 'M')
    gene_tss_table_dataframe <- promoters_dataframe %>%
        rename(chr=promoter_seqnames, tss_position=promoter_start, strand=promoter_strand) %>%
        filter(chr %in% chr_levels) %>%
        mutate(chr=factor(chr, levels=chr_levels)) %>%
        arrange(chr, tss_position) %>%
        mutate(tss_id=row_number()) %>%
        select(tss_id, gene_id, chr, tss_position, strand, promoter_source)

    # Write gene table
    fwrite(gene_table_dataframe, outfile, sep='\t')

    # Write gene TSS table
    tss_outfile <- gsub('gene_table.tsv', 'gene_tss_table.tsv', outfile)
    fwrite(gene_tss_table_dataframe, tss_outfile, sep='\t')

}

#######################################################
#######################################################
########## S2. Multiome peak-gene links
#######################################################
#######################################################

#############################################
########## 1. Process SCENT results
#############################################

process_scent_results <- function(infiles, outfile) {

    # Library
    library(GenomicRanges)

    # Read scent
    scent_dataframe <- fread(infiles[1])

    # Read peak annotations
    annotation_dataframe <- fread(infiles[2])

    # Read gene names
    gene_dataframe <- fread(infiles[3])

    # Filter
    result_dataframe <- scent_dataframe %>%
        left_join(annotation_dataframe, by=c('peak', 'gene')) %>%
        dplyr::rename(gene_name=gene) %>%
        left_join(gene_dataframe, by='gene_name') %>%
        group_by(gene_name, gene_id) %>% 
        mutate(link_nr=n()) %>%
        filter(beta > 0 & padj < 0.1) %>%
        mutate(
            seqid=gsub('chr(.*?):.*', '\\1', peak),
            start=gsub('.*:(.*)-.*', '\\1', peak),
            end=gsub('.*-(.*)', '\\1', peak),
            peak_id=glue('{gene_id}_{gene_name}_{cell_type}_multiome_link_{link_nr}_{range_source}_{distance_bp}bp_from_tss')
        ) %>% ungroup %>% select(seqid, start, end, peak_id)

    # Convert to GRanges
    multiome_ranges <- makeGRangesFromDataFrame(result_dataframe)
    names(multiome_ranges) <- result_dataframe$peak_id

    # Export
    rtracklayer::export(multiome_ranges, outfile)
}


#######################################################
#######################################################
########## S3. Gene overlaps
#######################################################
#######################################################

#############################################
########## 1.1 Process Huangfu ChIP-Seq
#############################################

process_huangfu_chip <- function(infiles, outfile) {

    # Split infiles
    tf_region_files <- infiles[grepl('narrowPeak', infiles)]
    metadata_file <- infiles[grepl('metadata', infiles)]

    # Read peaks
    tf_ranges <- lapply(tf_region_files, function(x) {
        pr <- rtracklayer::import(x)
        pr$name <- NULL
        names(pr) <- NULL
        pr$dataset <- gsub('.*/(.*?)_q0.05_narrow_peaks.narrowPeak', '\\1', x)
        pr$peak_number <- stringr::str_pad(seq_along(pr), width = 5, side = 'left', pad = '0')
        names(pr) <- glue::glue("{pr$dataset}_peak{pr$peak_number}")
        pr
    }) %>% do.call('c', .)
    
    # Read metadata
    metadata_dataframe <- fread(metadata_file) %>%
        mutate(cell_type_group = ifelse(grepl('DE_D.*', cell_type), 'ESC_DE_intermediate', cell_type), extra='')

    # Export
    rtracklayer::export(tf_ranges, outfile)
    fwrite(metadata_dataframe, gsub('peaks.bed.gz', 'sample_metadata.tsv', outfile), sep='\t')

}

#############################################
########## 1.2 Process ENCODE ChIP-Seq
#############################################

process_encode_chip <- function(infiles, outfile) {

    # Split infiles
    tf_region_files <- Sys.glob(file.path(infiles[1], '*.bigBed'))
    names(tf_region_files) <- gsub('(ENC.*).bigBed', '\\1', basename(tf_region_files))
    metadata_file <- infiles[2]

    # Read and process metadata
    metadata_dataframe <- fread(metadata_file) %>% 
        filter(assay_type=='TF ChIP-seq' & genome_assembly=='hg38') %>%
        mutate(
            cell_type_group=ifelse(cell_type %in% c('H1', 'H7', 'H9', 'HUES6', 'HUES48', 'HUES64', 'UCSF-4', 'WTC11'), 'ESC', 'other')
        ) %>% select(dataset=file_id, tf_gene_name, cell_type, cell_type_group, extra=experiment_id)

    # Subset to only TF ChIP-Seq datasets
    common_samples <- intersect(metadata_dataframe$dataset, names(tf_region_files))
    selected_tf_region_files <- tf_region_files[common_samples]

    # Read peaks
    n_total <- length(selected_tf_region_files)
    tf_ranges <- lapply(seq_along(selected_tf_region_files), function(i) {
        x <- selected_tf_region_files[i]
        message(sprintf("  [%d/%d] Processing: %s", i, n_total, x))
        pr <- rtracklayer::import(x)
        pr$dataset <- names(selected_tf_region_files)[i]
        pr$peak_number <- stringr::str_pad(seq_along(pr), width = 5, side = 'left', pad = '0')
        pr$name <- NULL
        names(pr) <- NULL
        names(pr) <- glue::glue("{pr$dataset}_peak{pr$peak_number}")
        pr
    }) %>% do.call('c', .)

    # Trim ranges to valid chromosome boundaries
    tf_ranges <- trim(tf_ranges)

    # If a range starts at negative position, set it to 1
    library(GenomicRanges)
    start(tf_ranges)[start(tf_ranges) < 1] <- 1

    # Remove chr
    seqlevels(tf_ranges) <- gsub('^chrM$', 'MT', gsub('^chr', '', seqlevels(tf_ranges)))

    # Export
    rtracklayer::export(tf_ranges, outfile)
    metadata_outfile <- gsub('peaks.bed.gz', 'sample_metadata.tsv', outfile)
    fwrite(metadata_dataframe, metadata_outfile, sep='\t')

}

#############################################
########## 1.3 ReMAP ChIP-Seq
#############################################

process_remap_chip <- function(infile, outfile) {

    # Library
    library(GenomicRanges)

    # Read peaks from input file
    # Expected columns: chr, start, end, dataset, score, strand, thickStart, thickEnd, RGB
    peak_dataframe <- fread(infile, header=FALSE, col.names=c('chr', 'start', 'end', 'dataset', 'score', 'strand', 'thickStart', 'thickEnd', 'RGB'))
    message(sprintf("Read %d peaks from %s", nrow(peak_dataframe), infile))

    # Label peaks with unique identifiers
    # Keep only essential columns (chr, start, end, dataset)
    # Remove 'chr' prefix from chromosome names
    # Generate zero-padded peak numbers per dataset
    # Create unique peak names combining dataset and peak number
    peak_dataframe <- peak_dataframe %>%
        select(chr:dataset) %>%
        group_by(dataset) %>%
        mutate(
            chr=gsub('chr', '', chr),
            peak_number = stringr::str_pad(row_number(), width = 5, side = 'left', pad = '0'),
            name = paste0(dataset, '_peak', peak_number)
        ) %>% ungroup
    message(sprintf("Labeled %d peaks with unique identifiers", nrow(peak_dataframe)))

    # Make metadata dataframe for each unique dataset
    # Extract TF gene name (middle component of dataset name, separated by dots)
    # Extract cell type (last component of dataset name)
    # Set cell type group to 'other' by default
    # Extract extra metadata (first component of dataset name)
    metadata_dataframe <- data.frame(dataset=unique(peak_dataframe$dataset)) %>%
        mutate(
            tf_gene_name=gsub('(.*?)\\.(.*?)\\.(.*)', '\\2', dataset),
            cell_type=gsub('(.*?)\\.(.*?)\\.(.*)', '\\3', dataset),
            cell_type_group='other',
            extra=gsub('(.*?)\\.(.*?)\\.(.*)', '\\1', dataset)
        )
    message(sprintf("Created metadata for %d datasets", nrow(metadata_dataframe)))

    # Export BED6 file with peaks
    bed_dataframe <- peak_dataframe %>%
        select(chr, start, end, name) %>%
        mutate(score=0, strand='*')
    fwrite(bed_dataframe, outfile, sep='\t', col.names=FALSE)
    message(sprintf("Exported %d peaks to %s", nrow(bed_dataframe), outfile))

    # Export sample metadata
    metadata_outfile <- gsub('peaks.bed.gz', 'sample_metadata.tsv', outfile)
    fwrite(metadata_dataframe, metadata_outfile, sep='\t')
    message(sprintf("Exported metadata to %s", metadata_outfile))

}

#############################################
########## 4. TOBIAS Footprints
#############################################

process_tobias_footprints <- function(infiles, outfile) {

    # Library
    library(TFBSTools)

    # Get peak_files
    peak_files <- Sys.glob(glue('{infiles[1]}/*/*/beds/*_bound.bed'))

    # Read jaspar matrix
    pfm_list <- readJASPARMatrix(infiles[2], matrixClass = "PFM")

    # Read all BED files, and extract motif-peak matches (motif in column 4, peak in column 10)
    peak_dataframe <- lapply(peak_files, function(x) {
        fread(x) %>% 
            group_by(V4) %>%
            mutate(
                V1=as.character(V1),
                V7=as.character(V7),
                cell_type=gsub('.*/(.*?h)/.*', '\\1', x),
                peak_number = stringr::str_pad(row_number(), width = 5, side = 'left', pad = '0'),
                name=glue('{cell_type}-{V4}_peak{peak_number}')
            ) %>% ungroup
    }) %>% bind_rows %>% select(chr=V1, start=V2, end=V3, name, score=V5, strand=V6) %>% distinct

    # Read TF IDs
    pfm_dataframe <- data.frame(
        motif_id   = sapply(pfm_list, ID),
        tf_gene_name = sapply(pfm_list, name)
    )

    # Get metadata
    metadata_dataframe <- peak_dataframe %>%
        mutate(dataset=gsub('(.*)_peak.*', '\\1', name)) %>%
        select(dataset) %>%
        distinct %>% 
        mutate(
            cell_type=gsub('(.*?)-.*', '\\1', dataset),
            cell_type_group=ifelse(cell_type=='', 'ES_0h', ifelse(cell_type=='DE_72h', 'DE', 'ESC_DE_intermediate')),
            extra=gsub('.*?-(.*)', '\\1', dataset),
            motif_id=gsub('.*_(MA.*)', '\\1', extra),
            extra=''
        ) %>% left_join(pfm_dataframe, by='motif_id') %>% select(dataset, tf_gene_name, cell_type, cell_type_group, extra)


    # Export BED file with peaks
    # Select chromosome, start, end, and peak name columns
    fwrite(peak_dataframe, outfile, sep='\t', col.names=FALSE)
    message(sprintf("Exported %d peaks to %s", nrow(peak_dataframe), outfile))

    # Export sample metadata
    metadata_outfile <- gsub('peaks.bed.gz', 'sample_metadata.tsv', outfile)
    fwrite(metadata_dataframe, metadata_outfile, sep='\t')
    message(sprintf("Exported metadata to %s", metadata_outfile))

}

#############################################
########## 5. ATAC peaks table
#############################################

make_atac_peaks_table <- function(infile, outfile) {

    # Set chromosome levels to ensure proper ordering and filtering
    chr_levels <- c(as.character(1:22), 'X', 'Y', 'M')

    # Read and process
    atac_peaks <- fread(infile, header=FALSE) %>%
        rename(chr=V1, start=V2, end=V3, atac_peak_name=V4) %>%
        mutate(chr=as.character(chr)) %>%
        filter(chr %in% chr_levels) %>%
        mutate(chr=factor(chr, levels=chr_levels)) %>%
        arrange(chr, start, end) %>%
        mutate(atac_peak_id=row_number()) %>%
        select(atac_peak_id, chr, start, end, atac_peak_name)

    # Write
    fwrite(atac_peaks, outfile, sep='\t')

}

#############################################
########## 5.1 ATAC peak counts (long format)
#############################################

make_atac_peak_counts <- function(infiles, outfile) {

    # Read peak table and count matrix
    peak_table <- fread(infiles[1])
    counts     <- fread(infiles[2])

    # Row-wise z-score: scale each peak across its samples
    sample_cols   <- setdiff(names(counts), "peak_id")
    count_matrix  <- as.matrix(counts[, ..sample_cols])
    zscore_matrix <- t(scale(t(count_matrix)))

    # Pivot z-scores to long format
    zscore_long <- as.data.table(zscore_matrix) %>%
        mutate(peak_id = counts$peak_id) %>%
        pivot_longer(-peak_id, names_to = "sample", values_to = "zscore")

    # Pivot counts to long, join z-scores and integer peak IDs
    result <- counts %>%
        pivot_longer(-peak_id, names_to = "sample", values_to = "normalized_count") %>%
        left_join(zscore_long, by = c("peak_id", "sample")) %>%
        left_join(peak_table %>% select(atac_peak_id, atac_peak_name),
                  by = c("peak_id" = "atac_peak_name")) %>%
        select(atac_peak_id, sample, normalized_count, zscore)

    fwrite(result, outfile, sep = "\t")

}

#############################################
########## 5.2 Get ATAC overlaps (GRanges)
#############################################

get_atac_overlaps <- function(infiles, outfile) {

    # Library
    library(GenomicRanges)
    library(rtracklayer)

    # Split files
    chip_file <- infiles[1]
    atac_file <- infiles[2]
    source_name <- gsub('(.*?)-peaks\\.bed\\.gz$', '\\1', basename(chip_file))
    message(glue('Processing ATAC overlaps for: {source_name}'))

    # Read chip-seq peaks — all sources output BED6
    chip_ranges <- rtracklayer::import(chip_file, format='BED')

    # Read ATAC peaks table (has atac_peak_id)
    atac_dt <- fread(atac_file)
    atac_ranges <- GRanges(
        seqnames     = atac_dt$chr,
        ranges       = IRanges(atac_dt$start + 1L, atac_dt$end),
        atac_peak_id = atac_dt$atac_peak_id
    )
    message(glue('  chip peaks: {length(chip_ranges)}, ATAC peaks: {length(atac_ranges)}'))

    # Find overlapping pairs and compute overlap width in bp
    hits <- findOverlaps(chip_ranges, atac_ranges, ignore.strand=TRUE)
    overlap_bp <- width(pintersect(
        chip_ranges[queryHits(hits)],
        atac_ranges[subjectHits(hits)],
        ignore.strand=TRUE
    ))

    message(glue('  overlapping pairs: {length(hits)}'))

    # Get hits
    chip_hits <- chip_ranges[queryHits(hits)]
    atac_hits <- atac_ranges[subjectHits(hits)]

    # Build result dataframe — unfiltered, for downstream threshold selection
    result_dataframe <- data.table(
        chr          = as.character(seqnames(chip_hits)),
        start        = start(chip_hits) - 1L,
        end          = end(chip_hits),
        tf_peak_name = chip_hits$name,
        strand       = as.character(strand(chip_hits)),
        atac_peak_id = atac_hits$atac_peak_id,
        overlap_bp   = overlap_bp
    ) %>% distinct(chr, start, end, tf_peak_name, strand, atac_peak_id, .keep_all=TRUE)

    fwrite(result_dataframe, outfile, sep='\t')
    message(glue('  written {nrow(result_dataframe)} rows to {outfile}'))

}

#############################################
########## 5.1 Overlap bp distribution
#############################################

get_overlap_bp_counts <- function(infile, outfile) {

    # Library
    require(ggplot2)

    # Get source name
    source_name <- gsub('(.*)-atac_overlaps\\.tsv\\.gz$', '\\1', basename(infile))
    message(glue('Counting overlap bp for: {source_name}'))

    # Read overlap_bp column by name
    overlap_bp_values <- fread(infile)$overlap_bp
    message(glue('Total overlaps: {length(overlap_bp_values)}'))

    # Count occurrences per overlap bp value
    count_dataframe <- data.table(overlap_bp = overlap_bp_values) %>%
        group_by(overlap_bp) %>%
        tally(name = 'count') %>%
        arrange(overlap_bp)

    # Write counts
    fwrite(count_dataframe, outfile, sep='\t')
    message(glue('Written {nrow(count_dataframe)} unique bp values to {outfile}'))

    # Plot
    plot_file <- gsub('.tsv', '.pdf', outfile)
    p <- ggplot(count_dataframe, aes(x=overlap_bp, y=count)) +
        geom_col(fill='steelblue', width=1) +
        # scale_x_continuous(limits=c(0, quantile(overlap_bp_values, 0.99)), labels=scales::comma, trans='log1p', breaks=c(0, 10^seq(0, 10))) +
        scale_x_continuous(limits=c(0, quantile(overlap_bp_values, 0.99)), labels=scales::comma) +
        scale_y_continuous(labels=scales::comma) +
        geom_vline(xintercept=50, linetype='dashed', color='red') +
        labs(x='Overlap (bp)', y='Count', title=glue('{source_name} - ATAC overlap distribution')) +
        theme_minimal(base_size=12)
    ggsave(plot_file, p, width=8, height=5)
    message(glue('Plot saved to {plot_file}'))

    # Plot binned version (binsize=10)
    plot_file_bin10 <- gsub('.tsv', '_bin10.pdf', outfile)
    p_bin10 <- ggplot(data.table(overlap_bp = overlap_bp_values), aes(x=overlap_bp)) +
        geom_histogram(fill='steelblue', binwidth=10, boundary=0) +
        scale_x_continuous(limits=c(0, quantile(overlap_bp_values, 0.99)), labels=scales::comma) +
        scale_y_continuous(labels=scales::comma) +
        geom_vline(xintercept=50, linetype='dashed', color='red') +
        labs(x='Overlap (bp)', y='Count', title=glue('{source_name} - ATAC overlap distribution (bin=10bp)')) +
        theme_minimal(base_size=12)
    ggsave(plot_file_bin10, p_bin10, width=8, height=5)
    message(glue('Binned plot saved to {plot_file_bin10}'))

}

#############################################
########## 6. Merge ATAC overlaps
#############################################

make_tf_peak_tables <- function(infiles, outfile) {

    # Minimum overlap thresholds — single definition used for both output tables
    min_overlap_bp <- c('tobias'=5L, 'encode_chipseq'=50L, 'remap_chipseq'=50L, 'huangfu-tf_chipseq'=50L) # setting 5 for TOBIAS because it's motifs rather than full ChIP-Seq peaks

    # Split infiles: dataset table vs per-source overlap files
    dataset_file  <- grep('dataset_table', infiles, value=TRUE)
    overlap_files <- grep('atac_overlaps', infiles, value=TRUE)

    # Read and filter all per-source overlap files
    overlaps <- lapply(overlap_files, function(x) {
        source_name <- gsub('(.*?)-atac_overlaps\\.tsv\\.gz$', '\\1', basename(x))
        fread(x) %>%
            mutate(chr=as.character(chr), source=source_name) %>%
            filter(overlap_bp >= min_overlap_bp[source_name])
    }) %>% bind_rows

    # Load dataset lookup table passed in via ruffus
    dataset_tables <- fread(dataset_file) %>%
        select(dataset_id, dataset)

    # tf_peaks: one row per unique TF peak, with dataset_id FK
    chr_levels <- c(as.character(1:22), 'X', 'Y', 'M')
    peak_dataframe <- overlaps %>%
        filter(chr %in% chr_levels) %>%
        distinct(chr, start, end, tf_peak_name, strand, source) %>%
        mutate(chr=factor(chr, levels=chr_levels)) %>%
        arrange(chr, start, end) %>%
        mutate(peak_id=row_number(), dataset=gsub('(.*)_peak.*', '\\1', tf_peak_name)) %>%
        left_join(dataset_tables, by='dataset') %>%
        select(peak_id, chr, start, end, tf_peak_name, strand, source, dataset_id)
    fwrite(peak_dataframe, outfile, sep='\t')

    # atac_tf_overlaps: junction table with integer FKs only
    junction_outfile <- gsub('merged_peaks', 'merged_atac_tf_overlaps', outfile)
    junction_dataframe <- overlaps %>%
        left_join(peak_dataframe %>% select(peak_id, tf_peak_name), by='tf_peak_name') %>%
        distinct(peak_id, atac_peak_id, overlap_bp) %>%
        mutate(overlap_id=row_number()) %>%
        select(overlap_id, peak_id, atac_peak_id, overlap_bp)
    fwrite(junction_dataframe, junction_outfile, sep='\t')

}

#############################################
########## 7. Get dataset tables
#############################################

make_tf_dataset_table <- function(infiles, outfile) {

    # Read all metadata files for this source
    result_dataframe <- lapply(infiles, function(x) {
        source_name <- gsub('(.*?)-sample_metadata.tsv', '\\1', basename(x))
        fread(x) %>% mutate(source=source_name)
    }) %>% bind_rows %>% mutate(dataset_id=row_number()) %>% select(dataset_id, everything())

    # Write
    fwrite(result_dataframe, outfile, sep='\t')

}

#######################################################
#######################################################
########## S4. Gene regions
#######################################################
#######################################################

#############################################
########## 1. Merge TSS regions with multiome peaks
#############################################

merge_gene_regions <- function(infiles, outfile) {

    # Read and add metadata
    peak_dataframe <- lapply(infiles, fread) %>% bind_rows %>%
        rename(chr = V1, start = V2, end = V3, gene_region = V4, score = V5, strand = V6) %>%
            mutate(
                gene_id=gsub('(.*?)_(.*?)_(.*)', '\\1', gene_region),
                gene_name=gsub('(.*?)_(.*?)_(.*)', '\\2', gene_region),
                gene_region_type=ifelse(grepl('promoter', gene_region), 'TSS_window', ifelse(grepl('multiome', gene_region), 'multiome_peak', 'other')),
                gene_region_subtype=ifelse(grepl('proximal', gene_region), 'proximal', ifelse(grepl('distal', gene_region), 'distal', ifelse(grepl('ES', gene_region), 'ES_multiome_peak', ifelse(grepl('DE', gene_region), 'DED2_multiome_peak', 'other')))),
                multiome_hicar_support=ifelse(grepl('HiCAR', gene_region), 'HiCAR_supported', 'no_HiCAR_support')
            )
            
    # Sort properly and set unique ID
    chr_levels <- c(as.character(1:22), "X", "Y", "M")
    peak_dataframe <- peak_dataframe %>%
        filter(chr %in% chr_levels) %>% # keep only standard chromosomes
        mutate(chr = factor(chr, levels = chr_levels)) %>%
        arrange(chr, start, end) %>%
        mutate(gene_region_id = row_number()) %>%
        relocate(gene_region_id, .before = 1)

    # Write
    fwrite(peak_dataframe, outfile, sep='\t')
}

#######################################################
#######################################################
########## S5. TF-gene overlaps
#######################################################
#######################################################

#############################################
########## 1. Get overlaps
#############################################

get_tf_gene_overlaps <- function(infiles, outfile) {

    # Library
    library(GenomicRanges)

    # Get gene regions
    gene_region_dataframe <- fread(infiles[1]) %>%
        filter(!is.na(chr) & chr != "")

    # Get TF regions
    tf_region_dataframe <- fread(infiles[2]) %>%
        filter(!is.na(chr) & chr != "")

    # Create GRanges objects for the gene regions and the TF binding regions
    gene_ranges <- makeGRangesFromDataFrame(gene_region_dataframe, seqnames.field='chr', start.field='start', end.field='end', starts.in.df.are.0based=TRUE)
    tf_ranges <- makeGRangesFromDataFrame(tf_region_dataframe, seqnames.field='chr', start.field='start', end.field='end', starts.in.df.are.0based=TRUE)

    # Find overlaps
    overlap_hits <- GenomicRanges::findOverlaps(
        query = gene_ranges,
        subject = tf_ranges,
        maxgap = -1L,
        minoverlap = 1L,
        type = "any",
        select = "all",
        ignore.strand = TRUE
    )

    # Resolve positional hits to actual PKs from source tables
    q_hits <- queryHits(overlap_hits)
    s_hits <- subjectHits(overlap_hits)

    overlap_dataframe <- data.frame(
        overlap_id     = seq_len(length(q_hits)),
        gene_region_id = gene_region_dataframe$gene_region_id[q_hits],
        peak_id        = tf_region_dataframe$peak_id[s_hits]
    )

    # Annotated version with human-readable names alongside the integer FKs
    result_dataframe <- overlap_dataframe %>%
        mutate(
            gene_region  = gene_region_dataframe$gene_region[q_hits],
            tf_peak_name = tf_region_dataframe$tf_peak_name[s_hits]
        )

    # Write
    fwrite(overlap_dataframe, outfile, sep='\t')
    fwrite(result_dataframe, gsub('.tsv.gz', '_annotated.tsv.gz', outfile), sep='\t')


}

# #############################################
# ########## 1. Region overlaps (level 1)
# #############################################

# get_overlaps <- function(infiles, outfile, additional_params) {

#     # Library
#     suppressPackageStartupMessages(require(GenomicRanges))

#     ### 1. Get parameters and files
#     # Get parameters
#     tf_range_type <- additional_params[1]
#     gene_range_type <- additional_params[2]
#     tf_region_regex <- additional_params[3]
#     gene_region_regex <- additional_params[4]

#     # Get files
#     tf_region_files <- Sys.glob(paste0(infiles[1], tf_region_regex))
#     gene_region_files <- Sys.glob(paste0(infiles[2], gene_region_regex))

#     ### 2. Get and fix TF regions
#     # Read TF regions
#     if (tf_range_type == 'atac_footprints') {

#         # For the footprints, read custom format and add names
#         tf_ranges <- lapply(tf_region_files, function(x) {
#             footprint_timepoint <- gsub('.*/04-tf_binding/(.*?)/.*', '\\1', x)
#             gr <- fread(x) %>%
#                 dplyr::select(seqid=V1, start=V2, end=V3, motif=V4, strand=V6) %>%
#                 makeGRangesFromDataFrame(keep.extra.columns = TRUE)
#             gr$name <- paste0(gr$motif, '_', footprint_timepoint, '_', stringr::str_pad(1:length(gr), pad='0', width=6))
#             gr$dataset <- paste0(gr$motif, '___', footprint_timepoint)
#             gr
#         }) %>% do.call('c', .)

#     } else if (tf_range_type == 'encode_H1_chipseq') {

#         # For encode, remove 'chr' prefix and add dataset names
#         tf_ranges <- lapply(tf_region_files, function(x) {
#             gr <- rtracklayer::import(x) %>% 
#                 as.data.frame %>%
#                 mutate(dataset = gsub('.*/(.*)-(H1)_ChIPSeq.*', '\\1___\\2', x)) %>%
#                 makeGRangesFromDataFrame(., keep.extra.columns=TRUE)
#         }) %>% do.call('c', .)
#         seqlevelsStyle(tf_ranges) <- 'Ensembl'

#     } else if (tf_range_type == 'encode_non_H1_chipseq') {

#         # For encode, remove 'chr' prefix and add dataset names
#         tf_ranges <- lapply(tf_region_files, function(x) {
#             gr <- rtracklayer::import(x) %>% 
#                 as.data.frame %>%
#                 mutate(dataset = gsub('.*/(.*)-ChIPSeq-(.*).bigBed', '\\1___\\2', x)) %>%
#                 makeGRangesFromDataFrame(., keep.extra.columns=TRUE)
#         }) %>% do.call('c', .)
#         seqlevelsStyle(tf_ranges) <- 'Ensembl'

#     } else if (tf_range_type == 'remap_chipseq') {

#         # Remap - some "name" columns contain multiple cell types separated by commas. Need to split these into multiple ranges, allowing one-to-many mapping.
#         # Otherwise, a peak that appears in multiple cell types only gets assigned to one row.
#         # The eventual goal is to have one row per TF-cell type-gene region overlap.
#         tf_ranges <- rtracklayer::import(tf_region_files) %>% 
#                     as.data.frame %>%
#                     mutate(cell_types = strsplit(gsub('.*\\:(.*)', '\\1', name), ',')) %>%
#                     unnest(cell_types) %>%
#                     mutate(tf_gene_name = gsub('(.*)\\:.*', '\\1', name), dataset = paste0(tf_gene_name, '___', cell_types)) %>%
#                     makeGRangesFromDataFrame(., keep.extra.columns=TRUE)
#         seqlevelsStyle(tf_ranges) <- 'Ensembl'

#     } else {

#         # For other types, just import - names should already be in the files
#         tf_ranges <- lapply(tf_region_files, function(x) {
#             rtracklayer::import(x)
#         }) %>% do.call('c', .)

#     }

#     ### 2.1 - Optional ATAC-Seq filtering for distal TF ChIP-seq linking
#     # If ATAC-Seq is included in the outfile name, read the ranges, and use them for filtering. This is necessary for higher accuracy in distal TF-gene linking.
#     if (grepl('-atac', outfile)) {

#         # Get ATC-Seq ranges
#         atac_file <- infiles[grepl('consensus_peaks', infiles)]

#         # Read and combine
#         atac_ranges <- rtracklayer::import(atac_file)

#         # Find overlaps
#         tf_ranges <- subsetByOverlaps(tf_ranges, atac_ranges, minoverlap = 1, type='any', ignore.strand=TRUE)
#     }

#     # Fix data as needed
#     if (tf_range_type %in% c('huangfu_tf_chipseq', 'huangfu_ptm_chipseq')) {
#         # Just extract dataset names from file names - remove the q value and directory
#         tf_ranges$dataset <- gsub('.*/(.*?)_q.*', '\\1', tf_ranges$name)
#     } else if (tf_range_type == 'encode_chipseq') {
#     } else if (tf_range_type == 'atac_footprints') {
#     } else if (tf_range_type == 'pauklim_ptm_chipseq') {
#         tf_ranges$dataset <- gsub('(.*?)_peak.*', '\\1', tf_ranges$name)
#     }

#     ### 3. Get and fix gene regions
#     # Read gene regions
#     gene_ranges <- lapply(gene_region_files, function(x) {
#         gr <- rtracklayer::import(x)
#         gr$gene_region_source <- gsub('.bed', '', basename(x))
#         gr
#     }) %>% do.call('c', .)

#     # Get overlaps
#     print('Finding overlaps...')
#     overlap_dataframe <- findOverlaps(
#         query=tf_ranges,
#         subject=gene_ranges,
#         maxgap=-1L,
#         minoverlap=0L,
#         type='any',
#         select='all',
#         ignore.strand=TRUE
#     ) %>% as.data.frame %>% mutate(
#         dataset = tf_ranges$dataset[queryHits], 
#         gene_region_name = gene_ranges$name[subjectHits],
#         gene_region_source = gene_ranges$gene_region_source[subjectHits]
#     ) %>% dplyr::select(dataset, gene_region_name, gene_region_source) %>% distinct

#     # Write
#     fwrite(overlap_dataframe, file=outfile, sep='\t')
#     print('Done!')

# }

# #############################################
# ########## 2. Condense overlaps (level 2)
# #############################################

# collapse_overlaps_level2 <- function(infiles, outfile) {

#     # Library
#     library(rlang)

#     # Read
#     overlap_dataframe <- fread(infiles[1]) %>% mutate(
#         gene_id = gsub('(.*?)_.*', '\\1', gene_region_name),
#         gene_name = gsub('.*?_(.*?)_.*', '\\1', gene_region_name)
#     )

#     # Extract tf source from name
#     tf_region_type <- gsub('.*level1/(.*?)-.*', '\\1', infiles[1])

#     # Extract TF names based on dataset type
#     if (tf_region_type %in% c('huangfu_tf_chipseq', 'huangfu_ptm_chipseq')) {

#         # Read metadata
#         metadata_dataframe <- fread(infiles[grepl('huangfu_chipseq_metadata', infiles)])

#         # Add cell type and tf gene name from metadata
#         overlap_dataframe <- overlap_dataframe %>% 
#             left_join(metadata_dataframe, by='dataset')

#     } else if (tf_region_type == 'encode_H1_chipseq') {

#         overlap_dataframe$tf_gene_name <- gsub('(.*)___.*', '\\1', overlap_dataframe$dataset)
#         overlap_dataframe$cell_type <- gsub('.*___(.*)', '\\1', overlap_dataframe$dataset)
        
#     } else if (tf_region_type == 'encode_non_H1_chipseq') {

#         # Read metadata
#         metadata_dataframe <- fread(infiles[grepl('ENCODE-human-ChIPseq-metadata', infiles)]) %>%
#             rename_all(make.names) %>% 
#             select(Accession, Target.of.assay, Files, Biosample.term.name) %>%
#             mutate(Files=strsplit(Files, ',')) %>%
#             unnest(Files) %>%
#             mutate(file_accession=gsub('/files/(.*)/', '\\1', Files), dataset=paste0(Target.of.assay, '___', file_accession)) %>% 
#             select(dataset, tf_gene_name=Target.of.assay, cell_type=Biosample.term.name)
            
#         # Add cell type and tf gene name from metadata
#         overlap_dataframe <- overlap_dataframe %>% 
#             left_join(metadata_dataframe, by='dataset')

#     } else if (tf_region_type == 'atac_footprints') {

#         overlap_dataframe$tf_gene_name <- toupper(gsub('(.*?)_.*', '\\1', overlap_dataframe$dataset))
#         overlap_dataframe$cell_type <- gsub('.*___(.*)', '\\1', overlap_dataframe$dataset)

#     } else if (tf_region_type == 'pauklim_ptm_chipseq') {

#         overlap_dataframe$tf_gene_name <- gsub('(.*?)___.*', '\\1', overlap_dataframe$dataset)
#         overlap_dataframe$cell_type <- gsub('DE_0h', 'ESC', gsub('.*_(.*)', 'DE_\\1', overlap_dataframe$dataset))

#     } else if (tf_region_type == 'remap_chipseq') {

#         overlap_dataframe$tf_gene_name <- gsub('(.*?)___.*', '\\1', overlap_dataframe$dataset)
#         overlap_dataframe$cell_type <- gsub('.*___(.*)', '\\1', overlap_dataframe$dataset)

#     }

#     # Get gene ID and name mappings
#     result_dataframe <- overlap_dataframe %>% mutate(
#         gene_id = gsub('(.*?)_.*', '\\1', gene_region_name),
#         gene_name = gsub('.*?_(.*?)_.*', '\\1', gene_region_name)
#     ) %>% select(tf_gene_name, gene_id, gene_name, gene_region_source, cell_type) %>% distinct

#     # Write
#     fwrite(result_dataframe, file=outfile, sep='\t')

# }

# #############################################
# ########## 3. Condense overlaps (level 3)
# #############################################

# collapse_overlaps_level3 <- function(infiles, outfile) {

#     # Library
#     library(rlang)

#     ### Process edge files
#     # Filter so that the HiCAR and multiome links need to be contained in ATAC regions
#     infiles_subset <- infiles[grepl('tss', infiles) | grepl('multiome-overlap', infiles)]

#     # Select desired gene region sources
#     selected_gene_region_sources <- c('Ensembl_TSS_ranges-at_tss', 'Ensembl_TSS_ranges-proximal', 'Ensembl_TSS_ranges-proximal-atac', 'Ensembl_TSS_ranges-distal-atac', 'ESC-multiome_linked_peaks', 'DED2-multiome_linked_peaks')#, 'ES-hicar_ranges-distal-atac', 'DE-hicar_ranges-distal-atac')

#     # Read and combine
#     edge_dataframe <- lapply(infiles_subset, function(infile) {
#         print(glue('Processing {infile}...'))
#         suffix <- if (grepl("atac-overlap", infile)) "-atac" else ''
#         fread(infile) %>% mutate(gene_region_source = paste0(gene_region_source, suffix), tf_region_type = gsub('.*level2/(.*?)-.*', '\\1', infile))
#     }) %>% bind_rows %>% filter(gene_region_source %in% selected_gene_region_sources)# & gene_id %in% gene_ids_and_names & tf_gene_name %in% gene_ids_and_names)

#     # Print all the unique tf region types found
#     print('TF region types found:')
#     print(unique(edge_dataframe$tf_region_type))

#     # Now the gene region sources
#     print('Gene region sources kept:')
#     print(unique(edge_dataframe$gene_region_source))

#     # Rename selected TFs. If a TF has multiple gene names, expand to multiple rows
#     tfs_to_rename <- list('BAF155'='SMARCC1', 'SMAD2_3'=c('SMAD2', 'SMAD3'))
#     edge_dataframe <- edge_dataframe %>% mutate(tf_gene_name = purrr::map(tf_gene_name, ~tfs_to_rename[[.x]] %||% .x)) %>% unnest(tf_gene_name)

#     # Select cell types to manually label
#     selected_cell_types <- list(
#         'ES'=c('ESC', 'hESC', 'HUES-64', 'HUES-8', 'UCLA1-hESCs', 'H1'),
#         'ESC_DE_intermediate'=c('DE_D2', 'DE_D1', 'DE_12h', 'DE_24h', 'DE_36h', 'DE_48h', 'DE_60h'),
#         'DE'=c('DE', 'DE_72h')
#     )

#     # Convert to mapping vector
#     cell_type_lookup <- tibble::enframe(selected_cell_types, name = "cell_type_group", value = "cell_type") %>% tidyr::unnest(cell_type) %>% pull(cell_type_group, cell_type)

#     # Filter
#     edge_dataframe <- edge_dataframe %>% 
#         mutate(
#             cell_type_group = case_when(
#                 cell_type %in% names(cell_type_lookup) ~ cell_type_lookup[cell_type],
#                 TRUE ~ 'Other'
#             )
#         )

#     # Write
#     qs::qsave(edge_dataframe, file=outfile)

# }

# #############################################
# ########## 4. Filter overlaps (level 3)
# #############################################

# filter_overlaps_level3 <- function(infiles, outfile) {

#     # Library
#     require(rhdf5)

#     # Filter
#     edge_dataframe <- qs::qread(infiles[1])

#     # Get gene names to filter - currently keeping all filtered genes + all TFs
#     gene_names <- lapply(infiles[2:3], function(x) {
#         gene_names <- h5read(x, "/coefs/axis0")
#         tf_gene_names <- gsub('(.*?)_.*', '\\1', h5read(x, "/coefs/axis1"))
#         return(c(gene_names, tf_gene_names))
#     }) %>% unique %>% unlist

#     # Filter
#     edge_dataframe <- edge_dataframe %>% 
#         filter(gene_name %in% gene_names & tf_gene_name %in% gene_names)

#     # Write
#     fwrite(edge_dataframe, file=outfile, sep='\t')
#     qs::qsave(edge_dataframe, file=gsub('.tsv.gz', '.qs', outfile))

# }

#######################################################
#######################################################
########## S4. Enrichment
#######################################################
#######################################################

#############################################
########## 1. Calculate enrichment
#############################################

get_tf_module_enrichment <- function(infiles, outfile) {

  # infiles = c(chipseq_file, hotspot_modules_file)
  library(Matrix)

  # ── 1. Load chipseq: read only the two needed columns, deduplicate ───────────
  chipseq <- fread(infiles[1], select = c("dataset", "gene_name"))
  chipseq <- unique(chipseq)

  # ── 2. Load module assignments ───────────────────────────────────────────────
  modules <- fread(infiles[2], select = c("gene_name", "gene_set"))

  # ── 3. Universe = all unique genes assigned to any module ────────────────────
  universe <- unique(modules$gene_name)
  N        <- length(universe)

  # ── 4. Restrict TF targets to genes present in the universe ─────────────────
  chipseq <- chipseq[gene_name %in% universe]

  # ── 5. Integer indices for sparse matrix construction ───────────────────────
  gene_idx <- setNames(seq_along(universe), universe)

  tfs    <- unique(chipseq$dataset)
  tf_idx <- setNames(seq_along(tfs), tfs)
  n_tf   <- length(tfs)

  mods    <- unique(modules$gene_set)
  mod_idx <- setNames(seq_along(mods), mods)
  n_mod   <- length(mods)

  chipseq[, `:=`(gi = gene_idx[gene_name], ti = tf_idx[dataset])]
  modules [, `:=`(gi = gene_idx[gene_name], mi = mod_idx[gene_set])]

  # ── 6. Sparse binary membership matrices ────────────────────────────────────
  tf_mat  <- sparseMatrix(i = chipseq$ti, j = chipseq$gi,
                          dims = c(n_tf,  N), dimnames = list(tfs,  universe))
  mod_mat <- sparseMatrix(i = modules$mi,  j = modules$gi,
                          dims = c(n_mod, N), dimnames = list(mods, universe))

  # ── 7. Overlap counts for all (TF, module) pairs via matrix multiply ─────────
  overlap_mat <- tf_mat %*% t(mod_mat)   # n_tf × n_mod

  # ── 8. Marginals ─────────────────────────────────────────────────────────────
  m_vec <- as.integer(rowSums(tf_mat))   # TF target count within universe
  k_vec <- as.integer(rowSums(mod_mat))  # module gene count

  # ── 9. Assemble result table and filter to pairs with overlap ────────────────
  result <- data.table(
    dataset        = rep(tfs,  times = n_mod),
    gene_set       = rep(mods, each  = n_tf),
    n_overlap      = as.integer(as.vector(overlap_mat)),
    n_tf_targets   = rep(m_vec, times = n_mod),
    n_module_genes = rep(k_vec, each  = n_tf),
    N              = N
  )
  result <- result[n_overlap > 0L]

  # ── 10. Vectorised statistics ─────────────────────────────────────────────────

  # Fisher's exact (one-sided enrichment via hypergeometric upper tail)
  result[, pval_fisher := phyper(
    n_overlap - 1L, n_tf_targets, N - n_tf_targets, n_module_genes,
    lower.tail = FALSE
  )]

  # 2×2 contingency cells
  result[, `:=`(
    a = n_overlap,
    b = n_tf_targets   - n_overlap,
    c = n_module_genes - n_overlap,
    d = N - n_tf_targets - n_module_genes + n_overlap
  )]

  result[, OR := (as.numeric(a) * d) / (as.numeric(b) * c)]  # Inf when b == 0 or c == 0

  # Chi-square with Yates continuity correction (cast to numeric to avoid integer overflow)
  result[, chisq_stat := as.numeric(N) *
           pmax(abs(as.numeric(a) * d - as.numeric(b) * c) - as.numeric(N) / 2, 0)^2 /
           (as.numeric(a + b) * (c + d) * (a + c) * (b + d))]
  result[, pval_chisq := pchisq(chisq_stat, df = 1L, lower.tail = FALSE)]

  # BH correction across all tested pairs
  result[, padj_fisher := p.adjust(pval_fisher, method = "BH")]

  result[, c("a", "b", "c", "d") := NULL]

  setorder(result, padj_fisher)

  fwrite(result, outfile, sep = "\t")
  result[]

}

#############################################
########## 2. Make TF-gene links per source
#############################################

make_tf_gene_links <- function(infiles, outfile) {

  # infiles = c(tf_gene_overlaps, gene_regions, tf_peaks, dataset_table)

  # ── 1. Load tables, selecting only needed columns ────────────────────────────
  overlaps <- fread(infiles[1], select = c("gene_region_id", "peak_id"))
  regions  <- fread(infiles[2], select = c("gene_region_id", "gene_name"))
  peaks    <- fread(infiles[3], select = c("peak_id", "source", "dataset_id"))
  datasets <- fread(infiles[4], select = c("dataset_id", "dataset"))

  # ── 2. Join to resolve gene names and dataset identities ─────────────────────
  setkey(overlaps, gene_region_id); setkey(regions, gene_region_id)
  overlaps <- overlaps[regions, on = "gene_region_id", nomatch = NULL]

  setkey(overlaps, peak_id); setkey(peaks, peak_id)
  overlaps <- overlaps[peaks, on = "peak_id", nomatch = NULL]

  setkey(overlaps, dataset_id); setkey(datasets, dataset_id)
  overlaps <- overlaps[datasets, on = "dataset_id", nomatch = NULL]

  # ── 3. Collapse to unique (source, dataset, gene_name) triples and write ─────
  links <- unique(overlaps[, .(source, dataset, gene_name)])
  fwrite(links, outfile, sep = "\t")

}

#############################################
########## 5. Condense overlaps (level 5)
#############################################

# collapse_overlaps_level5 <- function(infile, outfile) {

#     # Filter
#     edge_dataframe <- qs::qread(infile)

#     # Count number of cell types or datasets supporting each TF-gene interaction at proximal TSS regions
#     # For non-ES/DE ChIPs, further require overlap with ES/DE ATAC, to make sure the region is accessible 
#     # and more likely to be bound in principle
#     count_dataframe <- edge_dataframe %>%
#         filter((gene_region_source=='Ensembl_TSS_ranges-proximal' & cell_type_group %in% c('ES', 'ESC_DE_intermediate', 'DE')) | (gene_region_source=='Ensembl_TSS_ranges-proximal-atac' & cell_type_group =='Other')) %>%
#         mutate(tf_source = ifelse(tf_region_type=='atac_footprints', 'Footprint', 'ChIP'), cell_type_group=paste0('TSS_', tf_source, '_', cell_type_group)) %>%
#         group_by(tf_gene_name, gene_id, gene_name, cell_type_group) %>%
#         tally(name='nr_supporting_cell_types')

#     # Pivot into a wide-format dataframe containing the counts for each cell type group
#     result_dataframe <- count_dataframe %>%
#         pivot_wider(id_cols=c(tf_gene_name, gene_id, gene_name), names_from=cell_type_group, values_from=nr_supporting_cell_types, values_fill=0) %>%
#         ungroup

#     # Write
#     qs::qsave(result_dataframe, file=outfile)

# }


#######################################################
#######################################################
########## S. 
#######################################################
#######################################################

#############################################
########## . 
#############################################