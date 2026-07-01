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
########## S2. ATAC-seq peak definitions
#######################################################
#######################################################

#############################################
########## 1. ATAC peaks table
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
########## 2. ATAC peak counts (long format)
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


#######################################################
#######################################################
########## S3. TF binding
#######################################################
#######################################################

#############################################
########## 1. Process Huangfu ChIP-Seq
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
########## 2. Process Encode ChIP-Seq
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
########## 3. ReMAP ChIP-Seq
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
########## 5. Get TF binding dataset tables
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
########## S4. ATAC-gene links
#######################################################
#######################################################

#############################################
########## 1. Get ATAC peak-TSS distance links
#############################################

get_atac_tss_links <- function(infiles, outfile) {

    # Library
    library(GenomicRanges)

    # Read ATAC peak table
    atac_peak_dataframe <- fread(infiles[1], select = c("atac_peak_id", "chr", "start", "end"))

    # Read TSS table
    tss_dataframe <- fread(infiles[2], select = c("tss_id", "gene_id", "chr", "tss_position"))

    # Read ATAC peaks
    atac_ranges <- makeGRangesFromDataFrame(atac_peak_dataframe,
        seqnames.field = "chr", start.field = "start", end.field = "end",
        starts.in.df.are.0based = TRUE)
    atac_ranges$atac_peak_id <- atac_peak_dataframe$atac_peak_id

    # Read TSSs
    tss_ranges <- GRanges(
        seqnames = tss_dataframe$chr,
        ranges   = IRanges(start = tss_dataframe$tss_position, end = tss_dataframe$tss_position)
    )
    tss_ranges$tss_id  <- tss_dataframe$tss_id
    tss_ranges$gene_id <- tss_dataframe$gene_id

    # Find all ATAC-TSS pairs within 10 kb
    hits <- findOverlaps(atac_ranges, tss_ranges, maxgap = 10000L, ignore.strand = TRUE)

    # Build result
    result_dataframe <- data.table(
        atac_peak_id = atac_ranges$atac_peak_id[queryHits(hits)],
        tss_id       = tss_ranges$tss_id[subjectHits(hits)],
        gene_id      = tss_ranges$gene_id[subjectHits(hits)],
        distance_bp  = distance(atac_ranges[queryHits(hits)], tss_ranges[subjectHits(hits)])
    )

    # Write
    fwrite(result_dataframe, outfile, sep='\t')
}

#############################################
########## 2. Get unique multiome peaks
#############################################

get_unique_multiome_peaks <- function(infiles, outfile) {

    # Read all SCENT merged files and extract deduplicated peaks
    multiome_peak_table <- lapply(infiles, function(x) fread(x, select = 'peak')) %>%
        rbindlist %>%
        distinct(peak) %>%
        rename(multiome_peak = peak) %>%
        mutate(
            chr              = sub('chr', '', sub(':.*', '', multiome_peak)),
            start            = as.integer(sub('.*:(\\d+)-.*', '\\1', multiome_peak)),
            end              = as.integer(sub('.*-', '', multiome_peak)),
            multiome_peak_id = row_number()
        ) %>%
        select(multiome_peak_id, chr, start, end)

    # Write
    fwrite(multiome_peak_table, outfile, sep = '\t')
}

#############################################
########## 3. Process SCENT results
#############################################

process_scent_results <- function(infiles, outfile) {

    # Split infiles
    scent_files      <- infiles[grepl('scent_merged', infiles)]
    annotation_files <- infiles[grepl('gene_peak_file_annotated', infiles)]
    peak_table_file  <- infiles[grepl('multiome_peak_table', infiles)]

    # Read peak table for FK join (coordinates only — no redundant peak string)
    peak_table <- fread(peak_table_file)

    # Read and annotate each cell type
    result_dataframe <- lapply(seq_along(scent_files), function(i) {
        fread(scent_files[i]) %>%
            left_join(fread(annotation_files[i], select = c('gene', 'peak', 'range_source', 'distance_bp')),
                      by = c('gene', 'peak'))
    }) %>%
        rbindlist %>%
        rename('gene_name' = 'gene', 'multiome_peak' = 'peak') %>%
        mutate(
            chr   = sub('chr', '', sub(':.*', '', multiome_peak)),
            start = as.integer(sub('.*:(\\d+)-.*', '\\1', multiome_peak)),
            end   = as.integer(sub('.*-', '', multiome_peak))
        ) %>%
        left_join(peak_table, by = c('chr', 'start', 'end')) %>%
        select(-chr, -start, -end) %>%
        mutate(multiome_link_id = row_number()) %>%
        select(multiome_link_id, multiome_peak_id, everything())

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 4. Explore multiome-ATAC overlaps
#############################################

explore_multiome_atac_overlaps <- function(infiles, outfile) {

    # Library
    library(GenomicRanges)
    library(ggplot2)

    # Read inputs
    multiome_dt <- fread(infiles[grepl('multiome_peak_table', infiles)])
    atac_dt     <- fread(infiles[grepl('atac_peak_table', infiles)], select = c('atac_peak_id', 'chr', 'start', 'end'))

    # Build GRanges (0-based BED coords)
    multiome_ranges <- GRanges(
        seqnames         = multiome_dt$chr,
        ranges           = IRanges(multiome_dt$start + 1L, multiome_dt$end),
        multiome_peak_id = multiome_dt$multiome_peak_id,
        peak_width       = multiome_dt$end - multiome_dt$start
    )
    atac_ranges <- GRanges(
        seqnames     = atac_dt$chr,
        ranges       = IRanges(atac_dt$start + 1L, atac_dt$end),
        atac_peak_id = atac_dt$atac_peak_id,
        peak_width   = atac_dt$end - atac_dt$start
    )

    # Find all overlapping pairs and compute overlap width
    hits       <- findOverlaps(multiome_ranges, atac_ranges, ignore.strand = TRUE)
    overlap_bp <- width(pintersect(multiome_ranges[queryHits(hits)], atac_ranges[subjectHits(hits)], ignore.strand = TRUE))

    # Build per-pair table
    pairs_dt <- data.table(
        multiome_peak_id    = multiome_ranges$multiome_peak_id[queryHits(hits)],
        atac_peak_id        = atac_ranges$atac_peak_id[subjectHits(hits)],
        overlap_bp          = overlap_bp,
        multiome_peak_width = multiome_ranges$peak_width[queryHits(hits)],
        atac_peak_width     = atac_ranges$peak_width[subjectHits(hits)]
    ) %>%
        mutate(
            pct_multiome = overlap_bp / multiome_peak_width * 100,
            pct_atac     = overlap_bp / atac_peak_width * 100
        )

    # Summarize per multiome peak
    summary_dt <- multiome_dt[, .(multiome_peak_id)] %>%
        left_join(
            pairs_dt %>%
                group_by(multiome_peak_id) %>%
                summarise(
                    n_atac_hits       = n(),
                    best_overlap_bp   = max(overlap_bp),
                    best_pct_multiome = max(pct_multiome),
                    best_pct_atac     = max(pct_atac),
                    .groups           = 'drop'
                ),
            by = 'multiome_peak_id'
        ) %>%
        mutate(n_atac_hits = coalesce(n_atac_hits, 0L))

    fwrite(summary_dt, outfile, sep = '\t')
    message(glue('Total multiome peaks: {nrow(summary_dt)}'))
    message(glue('  No ATAC hit:  {sum(summary_dt$n_atac_hits == 0)}'))
    message(glue('  1 ATAC hit:   {sum(summary_dt$n_atac_hits == 1)}'))
    message(glue('  2+ ATAC hits: {sum(summary_dt$n_atac_hits >= 2)}'))

    # Plots
    plot_file <- gsub('\\.tsv$', '_plots.pdf', outfile)
    pdf(plot_file, width = 8, height = 5)

    hit_counts <- summary_dt %>%
        mutate(hits_group = ifelse(n_atac_hits >= 3, '3+', as.character(n_atac_hits))) %>%
        count(hits_group) %>%
        mutate(hits_group = factor(hits_group, levels = c('0', '1', '2', '3+')))
    print(ggplot(hit_counts, aes(x = hits_group, y = n)) +
        geom_col(fill = 'steelblue') +
        scale_y_continuous(labels = scales::comma) +
        labs(x = 'ATAC hits per multiome peak', y = 'Count', title = 'Hit multiplicity') +
        theme_minimal(base_size = 12))

    print(ggplot(pairs_dt, aes(x = overlap_bp)) +
        geom_histogram(fill = 'steelblue', binwidth = 10, boundary = 0) +
        scale_x_continuous(limits = c(0, quantile(pairs_dt$overlap_bp, 0.99)), labels = scales::comma) +
        scale_y_continuous(labels = scales::comma) +
        labs(x = 'Overlap (bp)', y = 'Count', title = 'Overlap width distribution') +
        theme_minimal(base_size = 12))

    print(ggplot(pairs_dt, aes(x = pct_multiome)) +
        geom_histogram(fill = 'steelblue', binwidth = 2, boundary = 0) +
        scale_x_continuous(limits = c(0, 100)) +
        scale_y_continuous(labels = scales::comma) +
        labs(x = '% of multiome peak covered', y = 'Count', title = 'pct_multiome distribution') +
        theme_minimal(base_size = 12))

    print(ggplot(pairs_dt, aes(x = pct_atac)) +
        geom_histogram(fill = 'steelblue', binwidth = 2, boundary = 0) +
        scale_x_continuous(limits = c(0, 100)) +
        scale_y_continuous(labels = scales::comma) +
        labs(x = '% of ATAC peak covered', y = 'Count', title = 'pct_atac distribution') +
        theme_minimal(base_size = 12))

    print(ggplot(pairs_dt, aes(x = pct_multiome, y = pct_atac)) +
        geom_hex(bins = 60) +
        scale_fill_viridis_c(trans = 'log10', labels = scales::comma) +
        labs(x = '% of multiome peak covered', y = '% of ATAC peak covered',
             title = 'pct_multiome vs pct_atac') +
        theme_minimal(base_size = 12))

    dev.off()
    message(glue('Plots saved to {plot_file}'))
}

#############################################
########## 5. Link multiome peaks to ATAC reference
#############################################

link_multiome_peaks_to_atac <- function(infiles, outfile, min_overlap_bp = 1L, min_pct_multiome = 50) {

    # Library
    library(GenomicRanges)

    # Read inputs
    multiome_dt <- fread(infiles[grepl('multiome_peak_table', infiles)])
    atac_dt     <- fread(infiles[grepl('atac_peak_table', infiles)], select = c('atac_peak_id', 'chr', 'start', 'end'))

    # Build GRanges (0-based BED coords)
    multiome_ranges <- GRanges(
        seqnames         = multiome_dt$chr,
        ranges           = IRanges(multiome_dt$start + 1L, multiome_dt$end),
        multiome_peak_id = multiome_dt$multiome_peak_id,
        peak_width       = multiome_dt$end - multiome_dt$start
    )
    atac_ranges <- GRanges(
        seqnames     = atac_dt$chr,
        ranges       = IRanges(atac_dt$start + 1L, atac_dt$end),
        atac_peak_id = atac_dt$atac_peak_id
    )

    # Find all overlapping pairs and compute overlap width
    hits       <- findOverlaps(multiome_ranges, atac_ranges, ignore.strand = TRUE)
    overlap_bp <- width(pintersect(multiome_ranges[queryHits(hits)], atac_ranges[subjectHits(hits)], ignore.strand = TRUE))

    result_dt <- data.table(
        multiome_peak_id    = multiome_ranges$multiome_peak_id[queryHits(hits)],
        atac_peak_id        = atac_ranges$atac_peak_id[subjectHits(hits)],
        overlap_bp          = overlap_bp,
        multiome_peak_width = multiome_ranges$peak_width[queryHits(hits)]
    ) %>%
        mutate(pct_multiome = overlap_bp / multiome_peak_width * 100) %>%
        filter(overlap_bp >= min_overlap_bp, pct_multiome >= min_pct_multiome) %>%
        group_by(multiome_peak_id) %>%
        slice_max(overlap_bp, n = 1, with_ties = FALSE) %>%
        ungroup %>%
        select(multiome_peak_id, atac_peak_id, overlap_bp, pct_multiome)

    message(glue('Matched: {nrow(result_dt)} / {nrow(multiome_dt)} multiome peaks'))
    message(glue('Unmatched: {nrow(multiome_dt) - nrow(result_dt)}'))

    # Write
    fwrite(result_dt, outfile, sep = '\t')
}


#######################################################
#######################################################
########## S5. ATAC-ChIP links
#######################################################
#######################################################

#############################################
########## 1. Get ATAC overlaps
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
########## 2. Overlap bp distribution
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


#######################################################
#######################################################
########## S6. ChIP-gene links
#######################################################
#######################################################

#############################################
########## 1. Make TF-gene links per source
#############################################

make_tf_gene_links <- function(infiles, outfile) {

    # Read per-source atac overlap files (infiles[1:4]), add source from filename
    atac_overlaps_dataframe <- rbindlist(lapply(infiles[1:4], function(f) {
        dt <- fread(f, select = c("tf_peak_name", "atac_peak_id"))
        dt[, source := sub("-atac_overlaps\\.tsv\\.gz$", "", basename(f))]
    }))

    # Parse dataset name from peak name and read annotation tables
    atac_overlaps_dataframe[, dataset := sub("_peak[0-9]+$", "", tf_peak_name)]
    tss_links_dataframe  <- fread(infiles[5], select = c("atac_peak_id", "gene_id"))
    datasets_dataframe   <- fread(infiles[6], select = c("dataset", "source", "tf_gene_name"))
    gene_table_dataframe <- fread(infiles[7], select = c("gene_id", "gene_name"))

    # Join and collapse to unique TF-gene links per source
    result_dataframe <- atac_overlaps_dataframe %>%
        inner_join(datasets_dataframe,   by = c("source", "dataset")) %>%
        inner_join(tss_links_dataframe,  by = "atac_peak_id") %>%
        inner_join(gene_table_dataframe, by = "gene_id") %>%
        filter(!is.na(tf_gene_name) & tf_gene_name != "") %>%
        distinct(source, dataset, tf_gene_name, gene_id, gene_name)

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')

}

#############################################
########## 2. Make TF-gene binding scores
#############################################

make_tf_gene_binding_scores <- function(infiles, outfile) {

    # Library
    library(jsonlite)

    # Read per-source atac overlap files (infiles[1:4]), filter overlap >= 50bp, add source
    atac_overlaps_dataframe <- rbindlist(lapply(infiles[1:4], function(f) {
        dt <- fread(f, select = c("tf_peak_name", "atac_peak_id", "overlap_bp"))
        dt <- dt[overlap_bp >= 50]
        dt[, source := sub("-atac_overlaps\\.tsv\\.gz$", "", basename(f))]
    }))

    # Parse dataset name from peak name and read annotation tables
    atac_overlaps_dataframe[, dataset := sub("_peak[0-9]+$", "", tf_peak_name)]
    tss_links_dataframe     <- fread(infiles[5], select = c("atac_peak_id", "gene_id", "distance_bp"))
    datasets_dataframe      <- fread(infiles[6], select = c("dataset", "source", "tf_gene_name"))
    gene_table_dataframe    <- fread(infiles[7], select = c("gene_id", "gene_name"))
    multiome_atac_dataframe <- fread(infiles[8], select = c("atac_peak_id"))

    # Flag multiome-linked ATAC peaks
    multiome_atac_dataframe <- multiome_atac_dataframe %>%
        distinct(atac_peak_id) %>%
        mutate(is_multiome = TRUE)

    # Build peak-level table: join all tables, flag multiome
    peaks_dataframe <- atac_overlaps_dataframe %>%
        inner_join(datasets_dataframe,     by = c("source", "dataset")) %>%
        filter(!is.na(tf_gene_name)) %>%
        inner_join(tss_links_dataframe,    by = "atac_peak_id") %>%
        inner_join(gene_table_dataframe,   by = "gene_id") %>%
        left_join(multiome_atac_dataframe, by = "atac_peak_id") %>%
        replace_na(list(is_multiome = FALSE))

    # Deduplicate to closest TSS per (source, tf_peak_name, atac_peak_id, gene_id)
    peaks_dataframe <- peaks_dataframe %>%
        group_by(source, tf_peak_name, atac_peak_id, gene_id) %>%
        slice_min(abs(distance_bp), n = 1, with_ties = FALSE) %>%
        ungroup()

    # Parameter sets: each entry is list(multiome_multiplier, decay_lambda)
    # decay formula: M^is_multiome * exp(-lambda * |distance_bp|)
    # decay_lambda half-life = ln(2) / lambda (in bp)
    param_sets <- list(
        A = list(multiome_multiplier = 3.0, decay_lambda = 5e-5),  # half-life ~14kb
        B = list(multiome_multiplier = 3.0, decay_lambda = 1e-4),  # half-life ~7kb
        C = list(multiome_multiplier = 3.0, decay_lambda = 1e-5),  # half-life ~69kb
        D = list(multiome_multiplier = 1.0, decay_lambda = 5e-5)   # no multiome boost
    )

    # Compute binding score for each parameter set and join into wide table
    score_list <- lapply(names(param_sets), function(label) {
        p <- param_sets[[label]]
        col_name <- paste0('binding_score_', label)
        peaks_dataframe %>%
            mutate(score = p$multiome_multiplier^is_multiome * exp(-p$decay_lambda * abs(distance_bp))) %>%
            group_by(source, tf_gene_name, gene_id, gene_name) %>%
            summarise(!!col_name := sum(score), .groups = 'drop')
    })

    result_dataframe <- Reduce(function(a, b) inner_join(a, b, by = c('source', 'tf_gene_name', 'gene_id', 'gene_name')), score_list)

    # Write scores table
    fwrite(result_dataframe, outfile, sep = '\t')

    # Write parameter JSON alongside the output file
    params_outfile <- file.path(dirname(outfile), 'TF_binding-tf_gene_binding_scores_params.json')
    write(toJSON(param_sets, auto_unbox = TRUE, pretty = TRUE), params_outfile)

}

#############################################
########## 3. Calculate enrichment
#############################################

get_tf_module_enrichment <- function(infiles, outfile) {

    # Library
    library(Matrix)

    # Read TF-gene links
    chipseq_dataframe <- unique(fread(infiles[1], select = c('tf_gene_name', 'gene_name')))
    chipseq_dataframe <- chipseq_dataframe[!is.na(tf_gene_name) & tf_gene_name != ""]

    # Read module assignments
    modules_dataframe <- fread(infiles[2], select = c('gene_name', 'gene_set'))

    # Universe = all unique genes assigned to any module
    universe <- unique(modules_dataframe$gene_name)
    N        <- length(universe)

    # Restrict TF targets to genes present in the universe
    chipseq_dataframe <- chipseq_dataframe[gene_name %in% universe]

    # Integer indices for sparse matrix construction
    gene_idx <- setNames(seq_along(universe), universe)

    tfs     <- unique(chipseq_dataframe$tf_gene_name)
    tf_idx  <- setNames(seq_along(tfs), tfs)
    n_tf    <- length(tfs)

    mods    <- unique(modules_dataframe$gene_set)
    mod_idx <- setNames(seq_along(mods), mods)
    n_mod   <- length(mods)

    chipseq_dataframe[, `:=`(gi = gene_idx[gene_name], ti = tf_idx[tf_gene_name])]
    modules_dataframe[, `:=`(gi = gene_idx[gene_name], mi = mod_idx[gene_set])]

    # Build sparse binary membership matrices
    tf_mat  <- sparseMatrix(i = chipseq_dataframe$ti, j = chipseq_dataframe$gi,
                            dims = c(n_tf, N), dimnames = list(tfs, universe))
    mod_mat <- sparseMatrix(i = modules_dataframe$mi, j = modules_dataframe$gi,
                            dims = c(n_mod, N), dimnames = list(mods, universe))

    # Compute all (TF, module) overlap counts via matrix multiply
    overlap_mat <- tf_mat %*% t(mod_mat)   # n_tf × n_mod

    # Marginals
    m_vec <- as.integer(rowSums(tf_mat))   # TF target count within universe
    k_vec <- as.integer(rowSums(mod_mat))  # module gene count

    # Assemble result and filter to pairs with at least one overlapping gene
    result_dataframe <- data.table(
        tf_gene_name   = rep(tfs,  times = n_mod),
        gene_set       = rep(mods, each  = n_tf),
        n_overlap      = as.integer(as.vector(overlap_mat)),
        n_tf_targets   = rep(m_vec, times = n_mod),
        n_module_genes = rep(k_vec, each  = n_tf),
        N              = N
    )
    result_dataframe <- result_dataframe[n_overlap > 0]

    # Fisher's exact test (one-sided enrichment via hypergeometric upper tail)
    result_dataframe[, pval_fisher := phyper(
        n_overlap - 1L, n_tf_targets, N - n_tf_targets, n_module_genes,
        lower.tail = FALSE
    )]

    # 2×2 contingency cells
    result_dataframe[, `:=`(
        a = n_overlap,
        b = n_tf_targets   - n_overlap,
        c = n_module_genes - n_overlap,
        d = N - n_tf_targets - n_module_genes + n_overlap
    )]

    # Odds ratio and chi-square with Yates continuity correction
    result_dataframe[, OR := (as.numeric(a) * d) / (as.numeric(b) * c)]
    result_dataframe[, chisq_stat := as.numeric(N) *
        pmax(abs(as.numeric(a) * d - as.numeric(b) * c) - as.numeric(N) / 2, 0)^2 /
        (as.numeric(a + b) * (c + d) * (a + c) * (b + d))]
    result_dataframe[, pval_chisq := pchisq(chisq_stat, df = 1L, lower.tail = FALSE)]

    # BH correction and sort
    result_dataframe[, padj_fisher := p.adjust(pval_fisher, method = 'BH')]
    result_dataframe[, c('a', 'b', 'c', 'd') := NULL]
    setorder(result_dataframe, padj_fisher)

    # Write
    fwrite(result_dataframe, outfile, sep='\t')

}

#############################################
########## 4. Calculate enrichment (per-dataset)
#############################################

get_tf_dataset_module_enrichment <- function(infiles, outfile) {

    # Library
    library(Matrix)

    # Read TF-gene links, keeping dataset identity (not collapsed to tf_gene_name)
    chipseq_dataframe <- unique(fread(infiles[1], select = c('dataset', 'source', 'tf_gene_name', 'gene_name')))
    chipseq_dataframe <- chipseq_dataframe[!is.na(tf_gene_name) & tf_gene_name != ""]

    # Read module assignments
    modules_dataframe <- fread(infiles[2], select = c('gene_name', 'gene_set'))

    # Universe = all unique genes assigned to any module
    universe <- unique(modules_dataframe$gene_name)
    N        <- length(universe)

    # Restrict targets to genes present in the universe
    chipseq_dataframe <- chipseq_dataframe[gene_name %in% universe]

    # dataset → (tf_gene_name, source) lookup for re-attaching identity after enrichment;
    # source is carried through so tf-database can resolve dataset_id via (dataset, source)
    dataset_to_tf <- unique(chipseq_dataframe[, .(dataset, tf_gene_name, source)])

    # Integer indices for sparse matrix construction
    gene_idx <- setNames(seq_along(universe), universe)

    datasets    <- unique(chipseq_dataframe$dataset)
    dataset_idx <- setNames(seq_along(datasets), datasets)
    n_dataset   <- length(datasets)

    mods    <- unique(modules_dataframe$gene_set)
    mod_idx <- setNames(seq_along(mods), mods)
    n_mod   <- length(mods)

    chipseq_dataframe[, `:=`(gi = gene_idx[gene_name], di = dataset_idx[dataset])]
    modules_dataframe[, `:=`(gi = gene_idx[gene_name], mi = mod_idx[gene_set])]

    # Build sparse binary membership matrices
    dataset_mat <- sparseMatrix(i = chipseq_dataframe$di, j = chipseq_dataframe$gi,
                                 dims = c(n_dataset, N), dimnames = list(datasets, universe))
    mod_mat     <- sparseMatrix(i = modules_dataframe$mi, j = modules_dataframe$gi,
                                 dims = c(n_mod, N), dimnames = list(mods, universe))

    # Compute all (dataset, module) overlap counts via matrix multiply
    overlap_mat <- dataset_mat %*% t(mod_mat)   # n_dataset × n_mod

    # Marginals
    m_vec <- as.integer(rowSums(dataset_mat))  # dataset target count within universe
    k_vec <- as.integer(rowSums(mod_mat))      # module gene count

    # Assemble result and filter to pairs with at least one overlapping gene
    result_dataframe <- data.table(
        dataset           = rep(datasets, times = n_mod),
        gene_set          = rep(mods,     each  = n_dataset),
        n_overlap         = as.integer(as.vector(overlap_mat)),
        n_dataset_targets = rep(m_vec, times = n_mod),
        n_module_genes    = rep(k_vec, each  = n_dataset),
        N                 = N
    )
    result_dataframe <- result_dataframe[n_overlap > 0]

    # Fisher's exact test (one-sided enrichment via hypergeometric upper tail)
    result_dataframe[, pval_fisher := phyper(
        n_overlap - 1L, n_dataset_targets, N - n_dataset_targets, n_module_genes,
        lower.tail = FALSE
    )]

    # 2×2 contingency cells
    result_dataframe[, `:=`(
        a = n_overlap,
        b = n_dataset_targets - n_overlap,
        c = n_module_genes    - n_overlap,
        d = N - n_dataset_targets - n_module_genes + n_overlap
    )]

    # Odds ratio and chi-square with Yates continuity correction
    result_dataframe[, OR := (as.numeric(a) * d) / (as.numeric(b) * c)]
    result_dataframe[, chisq_stat := as.numeric(N) *
        pmax(abs(as.numeric(a) * d - as.numeric(b) * c) - as.numeric(N) / 2, 0)^2 /
        (as.numeric(a + b) * (c + d) * (a + c) * (b + d))]
    result_dataframe[, pval_chisq := pchisq(chisq_stat, df = 1L, lower.tail = FALSE)]

    # BH correction and sort
    result_dataframe[, padj_fisher := p.adjust(pval_fisher, method = 'BH')]
    result_dataframe[, c('a', 'b', 'c', 'd') := NULL]

    # Re-attach tf_gene_name/source for readability and downstream dataset_id resolution
    result_dataframe <- merge(result_dataframe, dataset_to_tf, by='dataset', all.x=TRUE, sort=FALSE)
    setcolorder(result_dataframe, c('dataset', 'source', 'tf_gene_name', 'gene_set',
                                     'n_overlap', 'n_dataset_targets', 'n_module_genes', 'N',
                                     'pval_fisher', 'OR', 'chisq_stat', 'pval_chisq', 'padj_fisher'))
    setorder(result_dataframe, padj_fisher)

    # Write
    fwrite(result_dataframe, outfile, sep='\t')

}

