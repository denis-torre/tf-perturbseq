#################################################################
#################################################################
############### TF-PerturbSeq database - R Support #################
#################################################################
#################################################################
##### Author: Denis Torre
##### Affiliation: Huangfu Laboratory,
##### Memorial Sloan Kettering Cancer Center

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
########## S1. Gene tables
#######################################################
#######################################################

#############################################
########## 1. Gene table
#############################################

prepare_gene_table <- function(infiles, outfile) {

	library(rhdf5)

	# Read gene table
	gene_dataframe <- fread(infiles[[1]])

	# Read GTF and extract gene coordinates, name, and biotype
	gtf_dataframe <- fread(infiles[[2]], header=FALSE, sep='\t', skip='#') %>%
		filter(V3 == 'gene') %>%
		mutate(
			gene_id      = gsub('.*gene_id "([^"]+)".*',      '\\1', V9),
			gene_name    = gsub('.*gene_name "([^"]+)".*',    '\\1', V9),
			gene_biotype = gsub('.*gene_biotype "([^"]+)".*', '\\1', V9)
		) %>%
		select(chr = V1, chrom_start = V4, chrom_end = V5, gene_id, gene_name, gene_biotype) %>%
		as.data.table()

	# Read gene2ensembl mapping (human only, tax_id=9606)
	gene2ensembl_dataframe <- fread(infiles[[3]]) %>%
		filter(`#tax_id` == 9606) %>%
		select(GeneID, gene_id = Ensembl_gene_identifier) %>%
		distinct()

	# Read gene_info and select description + Other_designations
	gene_info_dataframe <- fread(infiles[[4]]) %>%
		filter(`#tax_id` == 9606) %>%
		select(GeneID, description, Other_designations) %>%
		mutate(description = ifelse(description == '-', NA_character_, description),
			   Other_designations = ifelse(Other_designations == '-', NA_character_, Other_designations))

	# Read gene_summary
	gene_summary_dataframe <- fread(infiles[[5]]) %>%
		filter(`#tax_id` == 9606) %>%
		select(GeneID, Summary) %>%
		mutate(Summary = ifelse(Summary == '-', NA_character_, Summary))

	# Merge gene_info and gene_summary by GeneID
	ncbi_dataframe <- gene2ensembl_dataframe %>%
		left_join(gene_info_dataframe, by='GeneID') %>%
		left_join(gene_summary_dataframe, by='GeneID') %>%
		select(-GeneID) %>%
		distinct(gene_id, .keep_all=TRUE)

	# Merge coordinates and NCBI annotations into gene table
	# Drop any columns from gtf that already exist in gene_dataframe to avoid
	# dplyr's .x/.y disambiguation on join.
	gtf_cols_to_drop <- intersect(c('gene_name', 'gene_biotype'), names(gene_dataframe))
	gtf_for_join <- if (length(gtf_cols_to_drop) > 0) {
		gtf_dataframe %>% select(-all_of(gtf_cols_to_drop))
	} else {
		gtf_dataframe
	}
	gene_dataframe <- gene_dataframe %>%
		left_join(gtf_for_join, by='gene_id') %>%
		left_join(ncbi_dataframe, by='gene_id') %>%
		as.data.table()

	# Read gRNA IDs from coefs HDF. The internal axis path depends on the pandas
	# HDF storage format: axis1 holds row labels in format='table', axis0 in
	# format='fixed'. Read both and select whichever contains underscore-delimited
	# gRNA IDs (e.g. "GENE_1"); fall back to axis0 if axis1 is absent or wrong type.
	axis0 <- tryCatch(h5read(infiles[[6]], 'coefs/axis0'), error=function(e) character(0))
	axis1 <- tryCatch(h5read(infiles[[6]], 'coefs/axis1'), error=function(e) character(0))
	grna_ids <- if (is.character(axis1) && any(grepl('_', axis1))) axis1 else axis0
	perturbed_genes <- grna_ids %>%
		strsplit('|', fixed=TRUE) %>%
		unlist() %>%
		sub('_.*$', '', .) %>%
		unique()

	# Build HGNC synonym → ensembl_gene_id map (prev_symbol + alias_symbol)
	hgnc <- fread(infiles[[7]], select=c('prev_symbol', 'alias_symbol', 'ensembl_gene_id'))
	prev_rows  <- hgnc[!is.na(prev_symbol),
		.(synonym=unlist(strsplit(prev_symbol,  '|', fixed=TRUE))), by=.(ensembl_gene_id)]
	alias_rows <- hgnc[!is.na(alias_symbol),
		.(synonym=unlist(strsplit(alias_symbol, '|', fixed=TRUE))), by=.(ensembl_gene_id)]
	synonym_map <- unique(rbind(prev_rows, alias_rows))

	# HDF gene names not directly in the gene table → resolve via HGNC synonyms
	unresolved  <- setdiff(perturbed_genes, gene_dataframe$gene_name)
	resolved_ids <- synonym_map[synonym %in% unresolved, unique(na.omit(ensembl_gene_id))]

	# Mark: direct name match OR resolved via HGNC synonym
	gene_dataframe[, in_perturbation_library := as.integer(
		gene_name %in% perturbed_genes | gene_id %in% resolved_ids
	)]

	# Append stub rows for perturbed genes absent from the gene table
	# (not expressed in ESC/DE, so filtered upstream; 144 found in GTF)
	already_present <- union(gene_dataframe$gene_name,
	                         gene_dataframe[gene_id %in% resolved_ids, gene_name])
	stub_names <- setdiff(perturbed_genes, c(already_present, 'control'))

	stubs <- gtf_dataframe[gene_name %in% stub_names] %>%
		distinct(gene_name, .keep_all=TRUE) %>%
		left_join(ncbi_dataframe, by='gene_id') %>%
		mutate(in_perturbation_library = 1L)
	gene_dataframe <- rbindlist(list(gene_dataframe, stubs), fill=TRUE)

	# Elect primary_gene per gene_name: highest mean TPM across samples, biotype as tiebreak
	biotype_rank <- c(protein_coding=1L, lncRNA=2L, processed_pseudogene=3L,
	                  transcribed_unprocessed_pseudogene=4L,
	                  transcribed_processed_pseudogene=4L,
	                  transcribed_unitary_pseudogene=4L,
	                  unprocessed_pseudogene=5L, TEC=6L)

	expr_mean <- fread(infiles[[8]], select=c('gene_id', 'tpm')) %>%
		.[, .(mean_tpm=mean(tpm, na.rm=TRUE)), by=gene_id]

	gene_dataframe <- gene_dataframe %>%
		left_join(expr_mean, by='gene_id') %>%
		mutate(
			mean_tpm     = ifelse(is.na(mean_tpm), 0, mean_tpm),
			biotype_rank = biotype_rank[gene_biotype] %>% replace_na(99L)
		) %>%
		arrange(gene_name, desc(mean_tpm), biotype_rank) %>%
		mutate(primary_gene = as.integer(!duplicated(gene_name))) %>%
		select(-mean_tpm, -biotype_rank) %>%
		as.data.table()

	# Rename ENSG column to ensg_id; assign sequential integer as gene_id PK
	setnames(gene_dataframe, 'gene_id', 'ensg_id')
	gene_dataframe[, gene_id := .I]
	setcolorder(gene_dataframe, c('gene_id', 'ensg_id'))

	# Write
	fwrite(gene_dataframe, outfile, sep='\t')
}

#############################################
########## 2. Gene TSS table
#############################################

prepare_gene_tss_table <- function(infiles, outfile) {

	tss_file        <- infiles[[1]]
	gene_table_file <- infiles[[2]]

	gene_table  <- fread(gene_table_file, select=c('gene_id', 'ensg_id'))
	ensg_to_int <- setNames(gene_table$gene_id, gene_table$ensg_id)

	gene_tss_table <- fread(tss_file)
	gene_tss_table[, gene_id := ensg_to_int[gene_id]]
	gene_tss_table <- gene_tss_table[!is.na(gene_id)]

	fwrite(gene_tss_table, outfile, sep='\t')
}

#############################################
########## 3. Gene synonym table
#############################################

prepare_gene_synonym_table <- function(infiles, outfile) {

	hgnc_file       <- infiles[[1]]
	gene_table_file <- infiles[[2]]

	gene_table  <- fread(gene_table_file, select=c('gene_id', 'ensg_id'))
	ensg_to_int <- setNames(gene_table$gene_id, gene_table$ensg_id)

	hgnc <- fread(hgnc_file, select=c('alias_symbol', 'prev_symbol', 'ensembl_gene_id'))
	hgnc <- hgnc[ensembl_gene_id %in% gene_table$ensg_id]

	split_synonyms <- function(dt, col, type) {
		dt[!is.na(get(col)),
		   .(synonym=trimws(unlist(strsplit(get(col), '|', fixed=TRUE))),
		     synonym_type=type),
		   by=.(gene_id=ensg_to_int[ensembl_gene_id])][nchar(synonym) > 0, .(synonym, gene_id, synonym_type)]
	}

	result <- unique(rbind(
		split_synonyms(hgnc, 'alias_symbol', 'alias_symbol'),
		split_synonyms(hgnc, 'prev_symbol',  'prev_symbol')
	))

	fwrite(result, outfile, sep='\t')
}

#######################################################
#######################################################
########## S2. ATAC tables
#######################################################
#######################################################

#############################################
########## 1. ATAC peak table
#############################################

prepare_atac_peak_table <- function(infiles, outfile) {

	# Read
	atac_peak_table <- fread(infiles[[1]])
	setnames(atac_peak_table, c('start', 'end'), c('chrom_start', 'chrom_end'))

	# Write
	fwrite(atac_peak_table, outfile, sep='\t')
}

#############################################
########## 2. ATAC peak counts
#############################################

prepare_atac_peak_counts <- function(infiles, outfile) {

	# Read
	atac_peak_counts <- fread(infiles[[1]])
	setnames(atac_peak_counts, 'sample', 'sample_name')

	# Write
	fwrite(atac_peak_counts, outfile, sep='\t')
}

#############################################
########## 3. Multiome-ATAC peak overlaps
#############################################

prepare_multiome_atac_overlaps <- function(infiles, outfile) {

	# Read pre-filtered multiome→ATAC assignments (≥50% multiome peak coverage, best hit per peak)
	atac_links  <- fread(infiles[[1]])   # multiome_peak_id, atac_peak_id
	links_table <- fread(infiles[[2]])   # multiome_peak_id, gene_name, cell_type, range_source, distance_bp
	gene_table  <- fread(infiles[[3]], select=c('gene_id', 'gene_name'))

	# Resolve gene_name → integer gene_id
	name_to_int <- setNames(gene_table$gene_id, gene_table$gene_name)

	# Join upstream ATAC assignments with gene link annotations and SCENIC+ stats
	result <- merge(atac_links[, .(multiome_peak_id, atac_peak_id)],
	                links_table[, .(multiome_peak_id, gene_name, cell_type,
	                                link_type=range_source, distance_to_tss=distance_bp,
	                                beta, se, z, p, boot_basic_p, padj, boot_basic_padj)],
	                by='multiome_peak_id')
	result[, gene_id := name_to_int[gene_name]]
	n_before <- nrow(result)
	result <- result[!is.na(gene_id)]
	message(glue('gene_id FK coverage: {nrow(result)}/{n_before} rows'))

	result <- unique(result[, .(atac_peak_id, gene_id, cell_type, link_type, distance_to_tss,
	                             beta, se, z, p, boot_basic_p, padj, boot_basic_padj)])
	fwrite(result, outfile, sep='\t')
}


#######################################################
#######################################################
########## S3. TF binding tables
#######################################################
#######################################################

#############################################
########## 1. TF dataset table
#############################################

prepare_tf_dataset_table <- function(infiles, outfile) {

	# Pass-through — TF-to-gene mapping is handled exclusively by tf_dataset_gene_table
	dataset_table <- fread(infiles[[1]])
	fwrite(dataset_table, outfile, sep='\t')
}

#############################################
########## 2. TF dataset gene table
#############################################

prepare_tf_dataset_gene_table <- function(infiles, outfile) {

	# Read
	dataset_table  <- fread(infiles[[1]], select=c('dataset_id', 'tf_gene_name'))
	gene_table     <- fread(infiles[[2]], select=c('gene_id', 'gene_name'))
	synonym_table  <- fread(infiles[[3]])
	synonym_table  <- synonym_table[!duplicated(synonym)]  # keep first gene_id if a synonym is ambiguous

	gene_names        <- gene_table$gene_name
	gene_lookup       <- setNames(gene_table$gene_id,   gene_table$gene_name)
	gene_id_to_name   <- setNames(gene_table$gene_name, gene_table$gene_id)
	gene_names_lower  <- tolower(gene_names)
	gene_lookup_lower <- setNames(gene_table$gene_id, gene_names_lower)

	syn_lookup        <- setNames(synonym_table$gene_id, synonym_table$synonym)
	syn_lookup_lower  <- setNames(synonym_table$gene_id, tolower(synonym_table$synonym))

	# Helper: expand range suffixes like SMAD2_3 -> SMAD2, SMAD3
	# Only expands when the suffix is <= 2 chars (digit or letter digit combo)
	expand_range <- function(base, suffixes) {
		candidates <- c()
		for (suf in suffixes) {
			if (nchar(suf) <= 2) {
				base_prefix <- sub('[0-9]+$', '', base)
				candidates <- c(candidates, paste0(base_prefix, suf))
			}
		}
		candidates
	}

	# Helper: resolve a single gene name string using all lookup methods
	resolve_part <- function(name, match_type) {
		if (name %in% gene_names)
			return(data.frame(gene_id=gene_lookup[name], gene_name=name, match_type=match_type, stringsAsFactors=FALSE))
		name_lower <- tolower(name)
		if (name_lower %in% gene_names_lower) {
			gname <- gene_names[gene_names_lower == name_lower][1]
			return(data.frame(gene_id=gene_lookup_lower[name_lower], gene_name=gname, match_type=match_type, stringsAsFactors=FALSE))
		}
		if (name %in% names(syn_lookup)) {
			gid <- syn_lookup[name]
			return(data.frame(gene_id=gid, gene_name=gene_id_to_name[unname(gid)], match_type=match_type, stringsAsFactors=FALSE))
		}
		if (name_lower %in% names(syn_lookup_lower)) {
			gid <- syn_lookup_lower[name_lower]
			return(data.frame(gene_id=gid, gene_name=gene_id_to_name[unname(gid)], match_type=match_type, stringsAsFactors=FALSE))
		}
		NULL
	}

	resolve_tf_name <- function(tf_name) {
		# 1. Exact match
		if (tf_name %in% gene_names)
			return(data.frame(gene_id=gene_lookup[tf_name], gene_name=tf_name, match_type='exact', stringsAsFactors=FALSE))

		# 2. Case-insensitive match
		tf_lower <- tolower(tf_name)
		if (tf_lower %in% gene_names_lower) {
			gname <- gene_names[gene_names_lower == tf_lower][1]
			return(data.frame(gene_id=gene_lookup_lower[tf_lower], gene_name=gname, match_type='case_insensitive', stringsAsFactors=FALSE))
		}

		# 3. Synonym match (exact then case-insensitive)
		if (tf_name %in% names(syn_lookup)) {
			gid <- syn_lookup[tf_name]
			return(data.frame(gene_id=gid, gene_name=gene_id_to_name[unname(gid)], match_type='synonym', stringsAsFactors=FALSE))
		}
		if (tf_lower %in% names(syn_lookup_lower)) {
			gid <- syn_lookup_lower[tf_lower]
			return(data.frame(gene_id=gid, gene_name=gene_id_to_name[unname(gid)], match_type='synonym', stringsAsFactors=FALSE))
		}

		rows <- list()

		# 4. Heterodimer: split on '::'
		if (grepl('::', tf_name, fixed=TRUE)) {
			for (p in strsplit(tf_name, '::', fixed=TRUE)[[1]]) {
				r <- resolve_part(p, 'heterodimer_part')
				if (!is.null(r)) rows[[length(rows)+1]] <- r
			}
			if (length(rows) > 0) return(bind_rows(rows))
		}

		# 5. Dash split: range expansion or fusion parts
		if (grepl('-', tf_name, fixed=TRUE)) {
			parts    <- strsplit(tf_name, '-', fixed=TRUE)[[1]]
			base     <- parts[1]
			suffixes <- parts[-1]
			base_row <- resolve_part(base, 'range_expansion')
			if (!is.null(base_row)) {
				rows[[length(rows)+1]] <- base_row
				for (e in expand_range(base, suffixes)) {
					r <- resolve_part(e, 'range_expansion')
					if (!is.null(r)) rows[[length(rows)+1]] <- r
				}
				# Return immediately only when range expansion produced results or all suffixes
				# are short (e.g. SMAD2-3). For long suffixes (e.g. EWSR1-FLI1) fall through
				# to the fusion path so both parts are captured.
				if (length(rows) > 1 || all(nchar(suffixes) <= 2)) return(bind_rows(rows))
				rows <- list()
			}
			for (p in parts) {
				r <- resolve_part(p, 'fusion_part')
				if (!is.null(r)) rows[[length(rows)+1]] <- r
			}
			if (length(rows) > 0) return(bind_rows(rows))
		}

		# 6. Underscore split: base gene, range expansion, or compound parts
		if (grepl('_', tf_name, fixed=TRUE)) {
			parts    <- strsplit(tf_name, '_', fixed=TRUE)[[1]]
			base     <- parts[1]
			suffixes <- parts[-1]
			base_row <- resolve_part(base, 'base_gene')
			if (!is.null(base_row)) {
				rows[[length(rows)+1]] <- base_row
				for (e in expand_range(base, suffixes)) {
					r <- resolve_part(e, 'range_expansion')
					if (!is.null(r)) rows[[length(rows)+1]] <- r
				}
				# Return immediately only when range expansion produced results or all suffixes
				# are short. For long suffixes (e.g. RUNX1_CBFB) fall through so both parts
				# are resolved as compound genes.
				if (length(rows) > 1 || all(nchar(suffixes) <= 2)) return(bind_rows(rows))
				rows <- list()
			}
			for (p in parts) {
				r <- resolve_part(p, 'compound_part')
				if (!is.null(r)) rows[[length(rows)+1]] <- r
			}
			if (length(rows) > 0) return(bind_rows(rows))
		}

		# No match
		return(NULL)
	}

	# Apply resolver to all unique tf_gene_names
	unique_names <- unique(dataset_table$tf_gene_name)
	resolved_list <- lapply(unique_names, function(nm) {
		res <- resolve_tf_name(nm)
		if (!is.null(res)) {
			res$tf_gene_name <- nm
			res
		}
	})
	resolved_map <- bind_rows(Filter(Negate(is.null), resolved_list))

	# Join back to get dataset_id; drop gene_name (recoverable via JOIN on gene_table)
	result_dataframe <- dataset_table %>%
		left_join(resolved_map, by='tf_gene_name') %>%
		filter(!is.na(gene_id)) %>%
		select(dataset_id, gene_id, match_type) %>%
		distinct()

	# Report
	n_datasets <- nrow(dataset_table)
	n_matched <- length(unique(result_dataframe$dataset_id))
	n_unique_names <- length(unique_names)
	n_resolved_names <- length(unique(resolved_map$tf_gene_name))
	message(glue('Resolved {n_resolved_names}/{n_unique_names} unique TF names ({round(n_resolved_names/n_unique_names*100,1)}%)'))
	message(glue('Datasets with gene match: {n_matched}/{n_datasets} ({round(n_matched/n_datasets*100,1)}%)'))
	message(glue('Output rows: {nrow(result_dataframe)}'))

	# Non-standard name mapping report
	exact_names    <- resolved_map %>% filter(match_type == 'exact') %>% pull(tf_gene_name) %>% unique()
	nonstandard    <- setdiff(unique_names, exact_names)
	mapped_ns <- resolved_map %>%
		filter(tf_gene_name %in% nonstandard) %>%
		group_by(tf_gene_name) %>%
		summarise(
			status       = 'mapped',
			match_type   = paste(unique(match_type), collapse=','),
			resolved_to  = paste(gene_name, collapse=','),
			.groups = 'drop'
		)
	missing_ns <- data.table(
		tf_gene_name = setdiff(nonstandard, resolved_map$tf_gene_name),
		status       = 'missing',
		match_type   = NA_character_,
		resolved_to  = NA_character_
	)
	name_report <- bind_rows(mapped_ns, missing_ns) %>% arrange(status, tf_gene_name)
	message(glue('{nrow(mapped_ns)} non-standard names resolved, {nrow(missing_ns)} still missing'))
	fwrite(name_report, sub('\\.tsv$', '-name_mapping_report.tsv', outfile), sep='\t')

	# Write
	fwrite(result_dataframe, outfile, sep='\t')
}

#############################################
########## 4. ATAC-TF overlaps
#############################################

prepare_atac_tf_overlaps <- function(infiles, outfile) {

	overlaps_file  <- infiles[[1]]
	atac_peak_file <- infiles[[2]]

	overlaps   <- fread(overlaps_file)
	atac_peaks <- fread(atac_peak_file, select=c('atac_peak_id', 'chrom_start', 'chrom_end'))
	atac_peaks[, atac_peak_width := chrom_end - chrom_start]

	result <- merge(overlaps, atac_peaks[, .(atac_peak_id, atac_peak_width)], by='atac_peak_id', all.x=TRUE)
	result[, pct_atac_covered := overlap_bp / atac_peak_width * 100]
	result[, atac_peak_width := NULL]
	setcolorder(result, c('overlap_id', 'peak_id', 'atac_peak_id', 'overlap_bp', 'pct_atac_covered'))

	fwrite(result, outfile, sep='\t', compress='gzip')
}

#######################################################
#######################################################
########## S4. ATAC-TSS links
#######################################################
#######################################################

#############################################
########## 1. ATAC-TSS links with FKs
#############################################

prepare_atac_tss_links <- function(infiles, outfile) {

	atac_tss_links <- fread(infiles[[1]])   # atac_peak_id, tss_id, gene_id (ENSG), distance_bp
	gene_table     <- fread(infiles[[3]], select=c('gene_id', 'ensg_id'))

	# Convert ENSG → integer gene_id
	ensg_to_int <- setNames(gene_table$gene_id, gene_table$ensg_id)
	atac_tss_links[, gene_id := ensg_to_int[gene_id]]

	# Report coverage; drop unmatched rows
	n_before <- nrow(atac_tss_links)
	atac_tss_links <- atac_tss_links[!is.na(gene_id) & !is.na(tss_id) & !is.na(atac_peak_id)]
	message(glue('atac_tss_links FK coverage: {nrow(atac_tss_links)}/{n_before} rows'))

	fwrite(atac_tss_links, outfile, sep='\t')
}

#######################################################
#######################################################
########## S7. TF module enrichment
#######################################################
#######################################################

#############################################
########## 1. Merged enrichment table (mfuzz + hotspot)
#############################################

prepare_tf_module_enrichment <- function(infiles, outfile) {

	# Split infiles: enrichment files, then module_table, gene_table, synonym_table (last 3)
	n                  <- length(infiles)
	synonym_table_file <- infiles[[n]]
	gene_table_file    <- infiles[[n - 1]]
	module_table_file  <- infiles[[n - 2]]
	enrichment_files   <- infiles[seq_len(n - 3)]

	# Read module_table for module_id lookup; rename to internal join keys
	gene_module_ref <- fread(module_table_file, select=c('module_id', 'source', 'module_name'))
	setnames(gene_module_ref, c('source', 'module_name'), c('module_collection', 'module'))

	# Read gene_table + synonym_table for tf_gene_name → gene_id resolution
	# (direct match, then synonym fallback — same as prepare_gmt_enrichment)
	gene_table    <- fread(gene_table_file, select=c('gene_id', 'gene_name'))
	synonym_table <- fread(synonym_table_file)[!duplicated(synonym)]
	name_to_id    <- setNames(gene_table$gene_id, gene_table$gene_name)
	syn_lookup    <- setNames(synonym_table$gene_id, synonym_table$synonym)

	# Read and stack all enrichment files with metadata from filename
	# New format: tf_gene_name column (no dataset column)
	enrichment_dataframe <- lapply(enrichment_files, function(f) {
		data <- fread(f)
		data$gene_set_collection <- basename(dirname(f))
		data$analysis_label <- gsub('-tf_module_enrichment\\.tsv$', '', basename(f))
		data
	}) %>% bind_rows()

	# Filter to selected analysis labels, split hotspot into super/submodule,
	# and add module_id FK
	# mfuzz gene_set format:   "ESC_DE-mfuzz_k7-cluster_5" → module='cluster_5'
	# hotspot gene_set format: "DE-10"   → gene_set_collection='hotspot_supermodule'
	#                          "DE-10.1" → gene_set_collection='hotspot_submodule'
	result_dataframe <- enrichment_dataframe %>%
		filter(analysis_label %in% c('DE-hotspot_modules',
		                              'ESC_DE-gene_clustering_data_var0.3_k7_top2000_unfiltered')) %>%
		mutate(
			gene_set_collection = case_when(
				gene_set_collection == 'hotspot_perturbseq' & grepl('\\.', gene_set) ~ 'hotspot_submodule',
				gene_set_collection == 'hotspot_perturbseq'                          ~ 'hotspot_supermodule',
				TRUE                                                                  ~ gene_set_collection
			)
		) %>%
		mutate(
			module_collection = if_else(gene_set_collection == 'mfuzz', 'mfuzz_k7', gene_set_collection),
			module = if_else(gene_set_collection == 'mfuzz', sub('.*-', '', gene_set), gene_set)
		) %>%
		left_join(as.data.frame(gene_module_ref), by=c('module_collection', 'module')) %>%
		select(-module_collection, -module, -analysis_label) %>%
		mutate(gene_id = coalesce(name_to_id[tf_gene_name], syn_lookup[tf_gene_name])) %>%
		relocate(module_id, .after=gene_set) %>%
		relocate(gene_set_collection, tf_gene_name, gene_id, .before=gene_set)

	n_null_mod <- sum(is.na(result_dataframe$module_id))
	if (n_null_mod > 0)
		message(glue('WARNING: {n_null_mod} enrichment rows have no matching module_id'))

	n_null_gene <- sum(is.na(result_dataframe$gene_id))
	if (n_null_gene > 0)
		message(glue('WARNING: {n_null_gene} enrichment rows have no matching gene_id'))

	setnames(result_dataframe, c('N', 'OR'), c('n_total', 'odds_ratio'))

	# Write
	fwrite(result_dataframe, outfile, sep='\t')
}

#############################################
########## 2. Merged enrichment table, per-dataset
#############################################

prepare_tf_dataset_module_enrichment <- function(infiles, outfile) {

	# Split infiles: enrichment files, then dataset_table, module_table, gene_table,
	# synonym_table (last 4)
	n                  <- length(infiles)
	synonym_table_file <- infiles[[n]]
	gene_table_file    <- infiles[[n - 1]]
	module_table_file  <- infiles[[n - 2]]
	dataset_table_file <- infiles[[n - 3]]
	enrichment_files   <- infiles[seq_len(n - 4)]

	# Read module_table for module_id lookup; rename to internal join keys
	gene_module_ref <- fread(module_table_file, select=c('module_id', 'source', 'module_name'))
	setnames(gene_module_ref, c('source', 'module_name'), c('module_collection', 'module'))

	# Read dataset_table for dataset_id lookup — join on (dataset, source), the same
	# composite key make_tf_gene_links uses upstream
	dataset_ref <- fread(dataset_table_file, select=c('dataset_id', 'dataset', 'source'))

	# Read gene_table + synonym_table for tf_gene_name → gene_id resolution
	# (direct match, then synonym fallback — same as prepare_gmt_enrichment)
	gene_table    <- fread(gene_table_file, select=c('gene_id', 'gene_name'))
	synonym_table <- fread(synonym_table_file)[!duplicated(synonym)]
	name_to_id    <- setNames(gene_table$gene_id, gene_table$gene_name)
	syn_lookup    <- setNames(synonym_table$gene_id, synonym_table$synonym)

	# Read and stack all enrichment files with metadata from filename
	enrichment_dataframe <- lapply(enrichment_files, function(f) {
		data <- fread(f)
		data$gene_set_collection <- basename(dirname(f))
		data$analysis_label <- gsub('-tf_dataset_module_enrichment\\.tsv$', '', basename(f))
		data
	}) %>% bind_rows()

	# Filter to selected analysis labels, split hotspot into super/submodule,
	# add module_id FK, and resolve dataset_id FK
	# mfuzz gene_set format:   "ESC_DE-mfuzz_k7-cluster_5" → module='cluster_5'
	# hotspot gene_set format: "DE-10"   → gene_set_collection='hotspot_supermodule'
	#                          "DE-10.1" → gene_set_collection='hotspot_submodule'
	result_dataframe <- enrichment_dataframe %>%
		filter(analysis_label %in% c('DE-hotspot_modules',
		                              'ESC_DE-gene_clustering_data_var0.3_k7_top2000_unfiltered')) %>%
		mutate(
			gene_set_collection = case_when(
				gene_set_collection == 'hotspot_perturbseq' & grepl('\\.', gene_set) ~ 'hotspot_submodule',
				gene_set_collection == 'hotspot_perturbseq'                          ~ 'hotspot_supermodule',
				TRUE                                                                  ~ gene_set_collection
			)
		) %>%
		mutate(
			module_collection = if_else(gene_set_collection == 'mfuzz', 'mfuzz_k7', gene_set_collection),
			module = if_else(gene_set_collection == 'mfuzz', sub('.*-', '', gene_set), gene_set)
		) %>%
		left_join(as.data.frame(gene_module_ref), by=c('module_collection', 'module')) %>%
		select(-module_collection, -module, -analysis_label) %>%
		mutate(gene_id = coalesce(name_to_id[tf_gene_name], syn_lookup[tf_gene_name])) %>%
		relocate(module_id, .after=gene_set) %>%
		relocate(gene_set_collection, dataset, tf_gene_name, gene_id, .before=gene_set)

	n_null_mod <- sum(is.na(result_dataframe$module_id))
	if (n_null_mod > 0)
		message(glue('WARNING: {n_null_mod} enrichment rows have no matching module_id'))

	n_null_gene <- sum(is.na(result_dataframe$gene_id))
	if (n_null_gene > 0)
		message(glue('WARNING: {n_null_gene} enrichment rows have no matching gene_id'))

	# Resolve dataset_id — join on (dataset, source), the same composite key
	# make_tf_gene_links uses upstream; "source" here is the original ChIP source
	# (encode_chipseq/huangfu-tf_chipseq/remap_chipseq/tobias), carried through
	# get_tf_dataset_module_enrichment's output for exactly this purpose. Drop
	# source afterward — it's not part of the tf_dataset_module_enrichment schema.
	result_dataframe <- result_dataframe %>%
		left_join(dataset_ref, by=c('dataset', 'source')) %>%
		select(-source) %>%
		relocate(dataset_id, .after=dataset)

	n_null_dataset <- sum(is.na(result_dataframe$dataset_id))
	if (n_null_dataset > 0)
		message(glue('WARNING: {n_null_dataset} enrichment rows have no matching dataset_id'))

	setnames(result_dataframe, c('N', 'OR'), c('n_total', 'odds_ratio'))

	# Write
	fwrite(result_dataframe, outfile, sep='\t')
}

#############################################
########## 3. GMT enrichment (chunked, filtered)
#############################################

prepare_gmt_enrichment <- function(infiles, outfile) {

	# Last two infiles are gene_table and synonym_table; the rest are GMT enrichment files
	gene_table    <- fread(infiles[[length(infiles) - 1]], select=c('gene_id', 'gene_name'))
	synonym_table <- fread(infiles[[length(infiles)]])[!duplicated(synonym)]
	gmt_files     <- infiles[seq_len(length(infiles) - 2)]

	# Build name → gene_id lookups
	name_to_id <- setNames(gene_table$gene_id, gene_table$gene_name)
	syn_lookup  <- setNames(synonym_table$gene_id, synonym_table$synonym)

	# Process each GMT file individually to avoid loading all into memory at once
	written <- FALSE
	for (f in gmt_files) {
		message(glue('Processing {basename(f)}...'))

		# Read full file then filter by significance — one file at a time
		data <- fread(f)[padj_fisher < 0.05]

		# Skip empty files once the header has already been written
		if (nrow(data) == 0 && written) next

		# Add gene_set_collection from filename — strip leading "TF_binding-" prefix so the
		# value is just the GMT collection name (e.g. "h_all", "c2_cp_kegg"), consistent
		# with the gene_set_collection values in gsea_grna_table
		coll <- gsub('-tf_module_enrichment\\.tsv$', '', basename(f))
		data$gene_set_collection <- sub('^[^-]+-', '', coll)

		result_dataframe <- data %>%
			relocate(gene_set_collection, tf_gene_name, .before=gene_set)

		setnames(result_dataframe, c('N', 'OR'), c('n_total', 'odds_ratio'))

		# Resolve tf_gene_name → gene_id (direct match, then synonym fallback)
		result_dataframe[, gene_id := name_to_id[tf_gene_name]]
		result_dataframe[is.na(gene_id), gene_id := syn_lookup[tf_gene_name[is.na(gene_id)]]]
		result_dataframe <- relocate(result_dataframe, gene_id, .after=tf_gene_name)

		# First file creates output (writes header even if 0 rows); subsequent files append
		fwrite(result_dataframe, outfile, sep='\t', append=written)
		written <- TRUE

		if (nrow(result_dataframe) > 0) {
			message(glue('  {nrow(result_dataframe)} rows written (after padj < 0.05 filter)'))
		}
	}

	# No GMT files found at all — write an empty file with the correct header so
	# build_sqlite_database can read it without error
	if (!written) {
		empty <- data.table(
			gene_set_collection=character(), tf_gene_name=character(), gene_id=integer(),
			gene_set=character(), n_overlap=integer(), n_tf_targets=integer(),
			n_module_genes=integer(), n_total=integer(), pval_fisher=double(),
			odds_ratio=double(), chisq_stat=double(), pval_chisq=double(), padj_fisher=double()
		)
		fwrite(empty, outfile, sep='\t')
		message('No GMT files found — empty output written')
	}
}

#######################################################
#######################################################
########## S9. PerturbSeq DE results
#######################################################
#######################################################

#############################################
########## 1. gRNA table
#############################################

prepare_grna_table <- function(infiles, outfile) {

	classifications <- fread(infiles[[1]])
	de_guides       <- fread(infiles[[2]])
	es_guides       <- fread(infiles[[3]])
	gene_table      <- fread(infiles[[4]], select=c('gene_id', 'gene_name'))
	gene_table      <- gene_table[!duplicated(gene_name)]

	guide_names <- rbind(
		de_guides[, .(gRNA_id, gene_name)],
		es_guides[, .(gRNA_id, gene_name)]
	)[!duplicated(gRNA_id)]

	grna_table <- classifications[, .(grna_name=gRNA_id, classification)] %>%
		left_join(guide_names, by=c('grna_name'='gRNA_id')) %>%
		mutate(active_in=classification) %>%
		left_join(gene_table, by='gene_name') %>%
		as.data.table()

	# Assign sequential integer PK
	grna_table[, grna_id := .I]
	fwrite(grna_table[, .(grna_id, grna_name, gene_name, gene_id, active_in)], outfile, sep='\t')
}

#############################################
########## 2. DE results
#############################################

prepare_de_results <- function(infiles, outfile) {

	library(rhdf5)

	coefs_file      <- infiles[[1]]
	adj_ps_file     <- infiles[[2]]
	grna_table_file <- infiles[[3]]
	gene_table_file <- infiles[[4]]

	grna_ref        <- fread(grna_table_file, select=c('grna_id', 'grna_name', 'active_in'))
	grna_name_to_id <- setNames(grna_ref$grna_id, grna_ref$grna_name)
	active_de_names <- grna_ref[active_in %in% c('DE', 'ES_DE'), grna_name]

	read_hdf_long <- function(file, key, value_col) {
		axis0 <- tryCatch(h5read(file, paste0(key, '/axis0')), error=function(e) character(0))
		axis1 <- tryCatch(h5read(file, paste0(key, '/axis1')), error=function(e) character(0))
		# rhdf5 reverses HDF5 dim order; always transpose so rows=gRNAs, cols=genes
		mat   <- t(h5read(file, paste0(key, '/block0_values')))
		# axis1 holds gRNA IDs in this file; axis0 holds gene names
		if (is.character(axis1) && any(grepl('_', axis1))) {
			grna_ids   <- axis1
			gene_names <- axis0
		} else {
			grna_ids   <- axis0
			gene_names <- axis1
		}
		rownames(mat) <- grna_ids
		colnames(mat) <- gene_names
		mat <- mat[rownames(mat) %in% active_de_names, , drop=FALSE]
		dt <- as.data.table(mat, keep.rownames='grna_id')
		melt(dt, id.vars='grna_id', variable.name='gene_name', value.name=value_col, variable.factor=FALSE)
	}

	coefs_long  <- read_hdf_long(coefs_file,  'coefs',  'coef')
	adj_ps_long <- read_hdf_long(adj_ps_file, 'adj_ps', 'padj')

	# coefs_long$grna_id is a text gRNA name (e.g. "KLF4_1") — rename for clarity
	setnames(coefs_long,  'grna_id', 'grna_name')
	setnames(adj_ps_long, 'grna_id', 'grna_name')

	de <- merge(coefs_long, adj_ps_long, by=c('grna_name', 'gene_name'))
	de <- de[!(is.na(coef) & is.na(padj))]

	gene_table      <- fread(gene_table_file, select=c('gene_id', 'gene_name'))
	gene_table      <- gene_table[!duplicated(gene_name)]
	de              <- merge(de, gene_table, by='gene_name', all.x=TRUE)

	n_before  <- nrow(de)
	de        <- de[!is.na(gene_id)]
	n_dropped <- n_before - nrow(de)
	if (n_dropped > 0) {
		message(glue('{n_dropped} DE rows dropped — gene_name not in gene_table ({round(n_dropped/n_before*100, 1)}%)'))
	}

	# Map text gRNA names to integer grna_id
	de[, grna_id := grna_name_to_id[grna_name]]
	de <- de[!is.na(grna_id)]

	de[, z_coef := {
		s <- sd(coef, na.rm=TRUE)
		if (is.na(s) || s == 0) rep(NA_real_, .N)
		else (coef - mean(coef, na.rm=TRUE)) / s
	}, by = gene_id]

	fwrite(de[, .(grna_id, gene_id, coef, z_coef, padj)], outfile, sep='\t', compress='gzip')
}

#######################################################
#######################################################
########## S7. Gene module table
#######################################################
#######################################################

#############################################
########## 1. Gene module table
#############################################

prepare_gene_module_table <- function(infiles, outfile) {

	module_table_file      <- outfile
	gene_module_table_file <- sub('module_table', 'gene_module_table', outfile)

	hotspot_file    <- infiles[[1]]
	mfuzz_file      <- infiles[[2]]
	gene_table_file <- infiles[[3]]
	synonym_file    <- infiles[[4]]

	gene_table      <- fread(gene_table_file, select=c('gene_id', 'ensg_id', 'gene_name'))
	gene_table      <- gene_table[!duplicated(gene_name)]
	gene_name_to_id <- setNames(gene_table$gene_id, gene_table$gene_name)
	ensg_to_int     <- setNames(gene_table$gene_id, gene_table$ensg_id)
	valid_ensg_ids  <- gene_table$ensg_id

	synonym_table   <- fread(synonym_file)[!duplicated(synonym)]
	syn_lookup      <- setNames(synonym_table$gene_id, synonym_table$synonym)

	hotspot <- fread(hotspot_file)
	hotspot[, gene_id := gene_name_to_id[gene_name]]
	na_mask <- is.na(hotspot$gene_id)
	hotspot$gene_id[na_mask] <- syn_lookup[hotspot$gene_name[na_mask]]
	n_syn <- sum(!is.na(hotspot$gene_id[na_mask]))
	na_mask <- is.na(hotspot$gene_id)
	hotspot$gene_id[na_mask] <- ifelse(hotspot$gene_name[na_mask] %in% valid_ensg_ids,
	                                    ensg_to_int[hotspot$gene_name[na_mask]], NA_integer_)
	n_ensg <- sum(!is.na(hotspot$gene_id[na_mask]))
	n_na   <- sum(is.na(hotspot$gene_id))
	if (n_syn  > 0) message(glue('{n_syn} hotspot gene(s) resolved via HGNC synonym'))
	if (n_ensg > 0) message(glue('{n_ensg} hotspot gene(s) resolved via direct Ensembl ID'))
	if (n_na   > 0) {
		unmatched <- unique(hotspot$gene_name[is.na(hotspot$gene_id)])
		message(glue('WARNING: {n_na} hotspot gene(s) unresolved — will have NULL gene_id:\n  {paste(unmatched, collapse=", ")}'))
	}

	super_rows <- hotspot[, .(gene_id, module=supermodule,
	                           module_collection='hotspot_supermodule')]
	sub_rows   <- hotspot[, .(gene_id, module=submodule,
	                           module_collection='hotspot_submodule')]

	mfuzz <- fread(mfuzz_file)
	mfuzz[, gene_id := gene_name_to_id[gene_name]]
	na_mask <- is.na(mfuzz$gene_id)
	mfuzz$gene_id[na_mask] <- syn_lookup[mfuzz$gene_name[na_mask]]
	n_syn <- sum(!is.na(mfuzz$gene_id[na_mask]))
	na_mask <- is.na(mfuzz$gene_id)
	mfuzz$gene_id[na_mask] <- ifelse(mfuzz$gene_name[na_mask] %in% valid_ensg_ids,
	                                  ensg_to_int[mfuzz$gene_name[na_mask]], NA_integer_)
	n_ensg <- sum(!is.na(mfuzz$gene_id[na_mask]))
	n_na   <- sum(is.na(mfuzz$gene_id))
	if (n_syn  > 0) message(glue('{n_syn} mfuzz gene(s) resolved via HGNC synonym'))
	if (n_ensg > 0) message(glue('{n_ensg} mfuzz gene(s) resolved via direct Ensembl ID'))
	if (n_na   > 0) {
		unmatched <- unique(mfuzz$gene_name[is.na(mfuzz$gene_id)])
		message(glue('WARNING: {n_na} mfuzz gene(s) unresolved — will have NULL gene_id:\n  {paste(unmatched, collapse=", ")}'))
	}
	mfuzz_rows <- mfuzz[, .(gene_id, module_collection='mfuzz_k7',
	                          module=paste0('cluster_', cluster))]

	cols <- c('gene_id', 'module_collection', 'module')
	result <- rbindlist(list(super_rows[, ..cols], sub_rows[, ..cols], mfuzz_rows[, ..cols]))

	# module_table: one row per unique module with size
	module_ref <- result[, .(size=.N), by=.(module_collection, module)]
	module_ref[, module_id := .I]
	fwrite(module_ref[, .(module_id, module_name=module, source=module_collection, size)],
	       module_table_file, sep='\t')

	# gene_module_table: one row per gene-module assignment with module FK (no gene_name)
	result <- module_ref[result, on=c('module_collection', 'module')]
	fwrite(result[, .(gene_id, module_id)],
	       gene_module_table_file, sep='\t')
}

#######################################################
#######################################################
########## S10. Gene ontology terms
#######################################################
#######################################################

#############################################
########## 1. GO term table
#############################################

prepare_go_term_table <- function(infiles, outfile) {

	lines   <- gsub('\r', '', readLines(infiles[[1]]))
	records <- list()
	in_term <- FALSE
	cur     <- list()

	flush_term <- function(cur) {
		id <- cur[['id']]
		if (!is.null(id) && startsWith(id, 'GO:')) {
			list(
				go_id       = id,
				go_name     = if (is.null(cur[['name']]))       '' else cur[['name']],
				namespace   = if (is.null(cur[['namespace']]))  '' else cur[['namespace']],
				definition  = if (is.null(cur[['definition']])) '' else cur[['definition']],
				is_obsolete = as.integer(isTRUE(cur[['is_obsolete']]))
			)
		}
	}

	for (line in lines) {
		if (line == '[Term]') {
			in_term <- TRUE
			cur     <- list()
		} else if (nchar(line) == 0 && in_term) {
			rec <- flush_term(cur)
			if (!is.null(rec)) records[[length(records) + 1]] <- rec
			in_term <- FALSE
			cur     <- list()
		} else if (startsWith(line, '[') && line != '[Term]') {
			in_term <- FALSE
			cur     <- list()
		} else if (in_term) {
			if      (startsWith(line, 'id: '))        cur[['id']]          <- substring(line, 5)
			else if (startsWith(line, 'name: '))      cur[['name']]        <- substring(line, 7)
			else if (startsWith(line, 'namespace: ')) cur[['namespace']]   <- substring(line, 12)
			else if (startsWith(line, 'def: '))       cur[['definition']]  <- sub('^def: "(.+)" \\[.*$', '\\1', line, perl=TRUE)
			else if (line == 'is_obsolete: true')     cur[['is_obsolete']] <- TRUE
		}
	}
	rec <- flush_term(cur)
	if (!is.null(rec)) records[[length(records) + 1]] <- rec

	dt <- rbindlist(records)
	# Rename text go_id to go_accession; assign sequential integer as go_id PK
	setnames(dt, 'go_id', 'go_accession')
	dt[, go_id := .I]
	setcolorder(dt, c('go_id', 'go_accession'))
	fwrite(dt, outfile, sep='\t')
}

#############################################
########## 2. GO module enrichment table
#############################################

prepare_go_module_enrichment <- function(infiles, outfile) {

	mfuzz_file         <- infiles[[1]]
	hotspot_sub_file   <- infiles[[2]]
	hotspot_super_file <- infiles[[3]]
	module_table_file  <- infiles[[4]]
	go_term_table_file <- infiles[[5]]

	keep_cols <- c('query', 'source', 'term_id', 'term_name',
	               'p_value', 'term_size', 'query_size', 'intersection_size', 'precision', 'recall')
	# 'precision' is a SQL reserved word; rename to term_precision after reading

	mfuzz <- fread(mfuzz_file, select=keep_cols)
	mfuzz[, `:=`(module_collection='mfuzz_k7', module=paste0('cluster_', query))]

	sub <- fread(hotspot_sub_file, select=keep_cols)
	sub[, `:=`(module_collection='hotspot_submodule', module=as.character(query))]

	sup <- fread(hotspot_super_file, select=keep_cols)
	sup[, `:=`(module_collection='hotspot_supermodule', module=as.character(query))]

	df <- rbindlist(list(mfuzz, sub, sup))

	# Map GO accession string (term_id for GO sources) to integer go_id
	go_ref <- fread(go_term_table_file, select=c('go_id', 'go_accession'))
	go_accession_to_id <- setNames(go_ref$go_id, go_ref$go_accession)
	df[, go_id := ifelse(startsWith(source, 'GO:'), go_accession_to_id[term_id], NA_integer_)]
	df[, go_id := as.integer(go_id)]

	module_ref <- fread(module_table_file, select=c('module_id', 'module_name', 'source'))
	setnames(module_ref, c('module_name', 'source'), c('module', 'module_collection'))
	df <- merge(df, module_ref, by=c('module_collection', 'module'), all.x=TRUE)

	n_null_mod <- sum(is.na(df$module_id))
	if (n_null_mod > 0)
		message(glue('WARNING: {n_null_mod} go_module_enrichment rows have no matching module_id'))

	setnames(df, 'precision', 'term_precision')
	out_cols <- c('module_id', 'source', 'term_id', 'go_id',
	              'term_name', 'p_value', 'term_size', 'query_size',
	              'intersection_size', 'term_precision', 'recall')
	fwrite(df[, ..out_cols], outfile, sep='\t')
}

#############################################
########## 3. GO gene table
#############################################

prepare_go_gene_table <- function(infiles, outfile) {

	gene2go_file       <- infiles[[1]]
	gene2ensembl_file  <- infiles[[2]]
	gene_table_file    <- infiles[[3]]
	go_term_table_file <- infiles[[4]]

	gene_table         <- fread(gene_table_file, select=c('gene_id', 'ensg_id'))
	ensg_to_int        <- setNames(gene_table$gene_id, gene_table$ensg_id)

	go_ref             <- fread(go_term_table_file, select=c('go_id', 'go_accession'))
	go_accession_to_id <- setNames(go_ref$go_id, go_ref$go_accession)

	gene2go <- fread(gene2go_file, select=1:5)
	setnames(gene2go, sub('^#', '', names(gene2go)))
	gene2go <- unique(gene2go[tax_id == 9606, .(GeneID, GO_ID, Evidence, Qualifier)])

	gene2ensembl <- fread(gene2ensembl_file, select=1:3)
	setnames(gene2ensembl, sub('^#', '', names(gene2ensembl)))
	gene2ensembl <- unique(gene2ensembl[tax_id == 9606, .(GeneID, Ensembl_gene_identifier)])

	df <- merge(gene2go, gene2ensembl, by='GeneID')
	setnames(df, c('Ensembl_gene_identifier', 'GO_ID', 'Evidence', 'Qualifier'),
	             c('ensg_id', 'go_accession', 'evidence', 'qualifier'))
	df <- unique(df[, .(ensg_id, go_accession, evidence, qualifier)])

	# Map to integer IDs; filter to rows with valid matches
	df[, gene_id := ensg_to_int[ensg_id]]
	df[, go_id   := go_accession_to_id[go_accession]]
	df <- df[!is.na(gene_id) & !is.na(go_id), .(gene_id, go_id, evidence, qualifier)]

	fwrite(df, outfile, sep='\t', compress='gzip')
}

#######################################################
#######################################################
########## S11. GSEA results
#######################################################
#######################################################

#############################################
########## 1. GSEA gRNA-level table
#############################################

prepare_gsea_grna_table <- function(infiles, outfile) {

	n                  <- length(infiles)
	module_table_file  <- infiles[[n]]
	go_term_table_file <- infiles[[n - 1]]
	grna_table_file    <- infiles[[n - 2]]
	gsea_files         <- infiles[seq_len(n - 3)]

	grna_ref           <- fread(grna_table_file, select=c('grna_id', 'grna_name'))
	grna_name_to_id    <- setNames(grna_ref$grna_id, grna_ref$grna_name)
	valid_grna_names   <- grna_ref$grna_name

	go_ref             <- fread(go_term_table_file, select=c('go_id', 'go_accession'))
	go_accession_to_id <- setNames(go_ref$go_id, go_ref$go_accession)

	module_ref <- fread(module_table_file, select=c('module_id', 'source', 'module_name'))
	setnames(module_ref, c('source', 'module_name'), c('module_collection', 'module'))

	chunks <- lapply(gsea_files, function(f) {
		fname <- basename(f)
		if (grepl('^DE-gsea-.+-active_guides\\.tsv$', fname)) {
			collection <- sub('^DE-gsea-(.+)-active_guides\\.tsv$', '\\1', fname)
		} else {
			message(glue('WARNING: unexpected GSEA filename: {fname}'))
			collection <- fname
		}

		df <- fread(f)
		pval_candidates <- c('pvalue', 'NOM p-val', 'pval', 'P.Value', 'p.val')
		pval_col <- intersect(pval_candidates, names(df))[1]
		if (!is.na(pval_col) && pval_col != 'pval') {
			setnames(df, pval_col, 'pval')
		} else if (is.na(pval_col)) {
			message(glue('WARNING: no p-value column found in {fname}; skipping'))
			return(NULL)
		}
		grna_candidates <- c('gRNA_id', 'grna_id', 'gRNA', 'guide_id')
		grna_col <- intersect(grna_candidates, names(df))[1]
		if (!is.na(grna_col) && grna_col != 'grna_id')
			setnames(df, grna_col, 'grna_id')
		setnames(df, 'pathway', 'gene_set', skip_absent=TRUE)
		df[, gene_set_collection := collection]

		if (grepl('hotspot', collection)) {
			df[, `:=`(
				module_collection = ifelse(grepl('.', gene_set, fixed=TRUE),
				                           'hotspot_submodule', 'hotspot_supermodule'),
				module            = gene_set
			)]
		} else if (grepl('clustering', collection)) {
			df[, `:=`(
				module_collection = 'mfuzz_k7',
				module            = sub('.*(cluster_\\d+).*', '\\1', gene_set, perl=TRUE)
			)]
		} else {
			df[, `:=`(module_collection=NA_character_, module=NA_character_)]
		}

		if (grepl('GO_', collection, fixed=TRUE)) {
			df[, go_accession := sub('.*\\((GO:\\d+)\\).*', '\\1', gene_set, perl=TRUE)]
			df[, go_id := go_accession_to_id[go_accession]]
		} else {
			df[, go_id := NA_integer_]
		}

		# Map text grna_id to integer; keep only matched gRNAs
		df[, grna_id := grna_name_to_id[grna_id]]
		df[!is.na(grna_id),
		   .(grna_id, gene_set_collection, gene_set,
		     module_collection, module, go_id,
		     NES, pval, padj, size)]
	})

	result <- if (length(chunks) > 0) rbindlist(chunks) else data.table(
		grna_id=integer(), gene_set_collection=character(), gene_set=character(),
		module_collection=character(), module=character(), go_id=integer(),
		NES=numeric(), pval=numeric(), padj=numeric(), size=integer(), module_id=integer()
	)

	result <- merge(result, module_ref, by=c('module_collection', 'module'), all.x=TRUE, sort=FALSE)
	setcolorder(result, c('grna_id', 'gene_set_collection', 'gene_set',
	                       'module_collection', 'module', 'module_id', 'go_id',
	                       'NES', 'pval', 'padj', 'size'))

	n_null_mod <- sum(!is.na(result$module_collection) & is.na(result$module_id))
	if (n_null_mod > 0)
		message(glue('WARNING: {n_null_mod} gsea_grna_table rows have a module_collection/module but no matching module_id'))

	fwrite(result, outfile, sep='\t', compress='gzip')
}

#############################################
########## 2. GSEA TF-level table
#############################################

prepare_gsea_tf_table <- function(infiles, outfile) {

	gsea_grna_file  <- infiles[[1]]
	gene_table_file <- infiles[[2]]
	grna_table_file <- infiles[[3]]

	gene_table      <- fread(gene_table_file, select=c('gene_id', 'gene_name'))
	gene_table      <- gene_table[!duplicated(gene_name)]
	gene_name_to_id <- setNames(gene_table$gene_id, gene_table$gene_name)

	grna_ref        <- fread(grna_table_file, select=c('grna_id', 'grna_name'))
	grna_id_to_name <- setNames(grna_ref$grna_name, as.character(grna_ref$grna_id))

	df <- fread(gsea_grna_file)
	df[, `:=`(
		grna_name = grna_id_to_name[as.character(grna_id)],
		direction = ifelse(NES > 0, 'up', 'down')
	)]
	df[, gene_name := sub('_.*', '', grna_name)]
	df <- df[padj < 0.05 & abs(NES) > 1.5]

	group_cols <- c('gene_name', 'gene_set_collection', 'gene_set',
	                'module_collection', 'module', 'module_id', 'go_id', 'direction')
	agg <- df[, .(n_grnas=uniqueN(grna_id), mean_NES=mean(NES), min_padj=min(padj)),
	           by=group_cols]

	agg <- agg[n_grnas >= 2]
	agg[, gene_id := gene_name_to_id[gene_name]]

	out_cols <- c('gene_name', 'gene_id', 'gene_set_collection', 'gene_set',
	              'module_collection', 'module', 'module_id', 'go_id',
	              'direction', 'n_grnas', 'mean_NES', 'min_padj')
	fwrite(agg[, ..out_cols], outfile, sep='\t')
}

#######################################################
#######################################################
########## S12. Bulk expression
#######################################################
#######################################################

#############################################
########## 1. Bulk expression table
#############################################

prepare_bulk_expression <- function(infiles, outfile) {

	expression_file <- infiles[[1]]
	gene_table_file <- infiles[[2]]

	gene_table  <- fread(gene_table_file, select=c('gene_id', 'ensg_id'))
	ensg_to_int <- setNames(gene_table$gene_id, gene_table$ensg_id)

	df <- fread(expression_file, select=c('gene_id', 'sample', 'counts', 'tpm'))
	setnames(df, 'sample', 'sample_name')
	df[, gene_id := ensg_to_int[gene_id]]
	df <- df[!is.na(gene_id)]
	fwrite(df, outfile, sep='\t', compress='gzip')
}

#######################################################
#######################################################
########## S13. Gene publication count
#######################################################
#######################################################

#############################################
########## 1. Gene publication count
#############################################

prepare_gene_publication_count <- function(infiles, outfile) {

	generif_file      <- infiles[[1]]
	gene_table_file   <- infiles[[2]]
	gene_synonym_file <- infiles[[3]]

	# Read generif (no header: col1=gene symbol, col2=PubMed ID)
	generif <- fread(generif_file, header=FALSE, col.names=c('gene_name', 'pmid'))

	# Direct gene_name → gene_id lookup from gene_table
	gene_table <- fread(gene_table_file, select=c('gene_id', 'gene_name'))
	name_to_id <- unique(gene_table, by='gene_name')[, setNames(gene_id, gene_name)]

	# Synonym → gene_id lookup (only used when direct match fails)
	syn_table  <- fread(gene_synonym_file, select=c('synonym', 'gene_id'))
	syn_to_id  <- unique(syn_table, by='synonym')[, setNames(gene_id, synonym)]

	# Map symbols: direct first, then synonym fallback
	generif[, gene_id := name_to_id[gene_name]]
	generif[is.na(gene_id), gene_id := syn_to_id[gene_name]]

	# Drop unmapped symbols
	generif <- generif[!is.na(gene_id)]

	# Count unique PMIDs per gene_id (deduplicate (gene_id, pmid) first to avoid
	# double-counting genes whose current name and synonym both appear in generif)
	result <- unique(generif, by=c('gene_id', 'pmid'))[
		, .(publication_count = .N), by=gene_id
	][order(-publication_count)]

	fwrite(result, outfile, sep='\t')
}

#######################################################
#######################################################
########## S14. Gene co-expression
#######################################################
#######################################################

#############################################
########## 1. Gene co-expression table
#############################################

prepare_gene_coexpression <- function(infiles, outfile) {

	library(arrow)

	parquet_file      <- infiles[[1]]
	gene_table_file   <- infiles[[2]]
	gene_synonym_file <- infiles[[3]]

	# Read parquet: 'index' col = row gene symbols; remaining cols = same gene symbols
	wide       <- as.data.table(read_parquet(parquet_file))
	gene_names <- wide$index
	wide[, index := NULL]

	# Gene symbol → Ensembl ID lookup
	gene_table <- fread(gene_table_file, select=c('gene_id', 'gene_name'))
	name_to_id <- unique(gene_table, by='gene_name')[, setNames(gene_id, gene_name)]

	syn_table  <- fread(gene_synonym_file, select=c('synonym', 'gene_id'))
	syn_to_id  <- unique(syn_table, by='synonym')[, setNames(gene_id, synonym)]

	# Map symbols to Ensembl IDs (direct match first, synonym fallback)
	gene_ids          <- name_to_id[gene_names]
	missing           <- is.na(gene_ids)
	gene_ids[missing] <- syn_to_id[gene_names[missing]]

	# Keep only mapped genes
	mapped       <- which(!is.na(gene_ids))
	mapped_names <- gene_names[mapped]
	mapped_ids   <- gene_ids[mapped]

	message(glue('Mapped {length(mapped)} / {length(gene_names)} genes'))

	# Subset to mapped genes and convert to matrix; free wide table immediately
	mat <- as.matrix(wide[mapped, ..mapped_names])
	rm(wide); gc()

	# Build upper-triangle long-format table
	idx <- which(upper.tri(mat), arr.ind=TRUE)
	result <- data.table(
		gene_id_1 = mapped_ids[idx[, 1]],
		gene_id_2 = mapped_ids[idx[, 2]],
		z_score   = mat[idx]
	)
	rm(mat, idx); gc()

	message(glue('Writing {nrow(result)} rows to {outfile}'))
	fwrite(result, outfile, sep='\t', compress='gzip')
}

#######################################################
#######################################################
########## S16. Histone PTM ChIP-seq tables
#######################################################
#######################################################

#############################################
########## 1. PTM dataset table
#############################################

prepare_ptm_dataset_table <- function(infiles, outfile) {

	library(stringr)

	# Last infile is the encode sample_metadata.tsv; the rest are ptm_links files
	n                    <- length(infiles)
	encode_metadata_file <- infiles[[n]]
	links_files          <- infiles[seq_len(n - 1)]

	# Stack all ptm_links files and extract unique (source, dataset) pairs
	datasets <- unique(rbindlist(lapply(links_files, fread, select=c('source', 'dataset'))))

	# Parse PTM name from dataset string (e.g. H3K27ac, H3K4me1)
	datasets[, ptm_name := str_extract(dataset, 'H3K[0-9]+[a-z]+[0-9]*')]

	# huangfu: "DE-H3K27ac" → cell_type=DE; pauklim has no explicit cell type
	datasets[source == 'huangfu_ptm_chipseq', cell_type := str_extract(dataset, '^[^-]+')]
	datasets[source == 'pauklim_ptm_chipseq', cell_type := NA_character_]

	# pauklim: "H3K27ac_12h" → timepoint=12h; huangfu has no timepoint
	datasets[source == 'pauklim_ptm_chipseq', timepoint := str_extract(dataset, '[0-9]+h$')]
	datasets[source == 'huangfu_ptm_chipseq', timepoint := NA_character_]

	# encode: dataset is an opaque ENCFF accession, not a parseable string —
	# resolve ptm_name/cell_type via the encode sample_metadata.tsv instead
	encode_metadata         <- fread(encode_metadata_file, select=c('dataset', 'histone_mark', 'cell_type'))
	encode_mark_lookup      <- setNames(encode_metadata$histone_mark, encode_metadata$dataset)
	encode_cell_type_lookup <- setNames(encode_metadata$cell_type,    encode_metadata$dataset)
	datasets[source == 'encode_ptm_chipseq', ptm_name  := encode_mark_lookup[dataset]]
	datasets[source == 'encode_ptm_chipseq', cell_type := encode_cell_type_lookup[dataset]]
	datasets[source == 'encode_ptm_chipseq', timepoint := NA_character_]

	datasets[, ptm_dataset_id := .I]
	setcolorder(datasets, c('ptm_dataset_id', 'dataset', 'source', 'ptm_name', 'cell_type', 'timepoint'))

	fwrite(datasets, outfile, sep='\t')
}

#############################################
########## 2. PTM-ATAC linkage table
#############################################

prepare_ptm_atac_links <- function(infiles, outfile) {

	# Last two infiles are lookup tables; the rest are ptm_links files
	n                <- length(infiles)
	links_files      <- infiles[seq_len(n - 2)]
	ptm_dataset_file <- infiles[[n - 1]]
	atac_peak_file   <- infiles[[n]]

	# Read lookup tables
	ptm_dataset <- fread(ptm_dataset_file, select=c('ptm_dataset_id', 'source', 'dataset'))
	atac_peaks  <- fread(atac_peak_file,   select=c('atac_peak_id', 'atac_peak_name'))

	# Build lookup vectors
	ptm_key  <- setNames(ptm_dataset$ptm_dataset_id,
	                     paste(ptm_dataset$source, ptm_dataset$dataset, sep='|'))
	peak_key <- setNames(atac_peaks$atac_peak_id, atac_peaks$atac_peak_name)

	# Stack ptm_links and resolve FKs
	links <- rbindlist(lapply(links_files, fread))
	links[, ptm_dataset_id := ptm_key[paste(source, dataset, sep='|')]]
	links[, atac_peak_id   := peak_key[peak]]

	n_before <- nrow(links)
	links <- links[!is.na(ptm_dataset_id) & !is.na(atac_peak_id)]
	message(glue('ptm_atac_links FK coverage: {nrow(links)}/{n_before} rows'))

	fwrite(links[, .(ptm_dataset_id, atac_peak_id)], outfile, sep='\t', compress='gzip')
}

#######################################################
#######################################################
########## S17. Bulk peak-gene correlation
#######################################################
#######################################################

#############################################
########## 1. Peak-gene correlation table
#############################################

prepare_peak_gene_correlation <- function(infiles, outfile) {

	library(qs)

	correlation_file     <- infiles[[1]]
	tss_file      <- infiles[[2]]
	multiome_file <- infiles[[3]]
	peak_file     <- infiles[[4]]
	gene_file     <- infiles[[5]]

	# Read lookup tables
	peak_dataframe <- fread(peak_file, select=c('atac_peak_id', 'atac_peak_name'))
	gene_dataframe <- fread(gene_file, select=c('gene_id', 'ensg_id'))

	# Get unique linked pairs from both link tables
	pairs_dataframe <- bind_rows(
		fread(tss_file,      select=c('atac_peak_id', 'gene_id')),
		fread(multiome_file, select=c('atac_peak_id', 'gene_id'))
	) %>% distinct %>%
		left_join(peak_dataframe, by='atac_peak_id') %>%
		left_join(gene_dataframe, by='gene_id')

	# Load correlation matrix (rows = ATAC peak names, cols = ENSG IDs)
	correlation_matrix <- qread(correlation_file)

	# Extract correlations for linked pairs present in the matrix
	result_dataframe <- pairs_dataframe %>%
		filter(atac_peak_name %in% rownames(correlation_matrix), ensg_id %in% colnames(correlation_matrix)) %>%
		mutate(correlation = correlation_matrix[cbind(atac_peak_name, ensg_id)]) %>%
		filter(!is.na(correlation)) %>%
		select(atac_peak_id, gene_id, correlation)

	rm(correlation_matrix); gc()

	message(glue('{nrow(result_dataframe)} / {nrow(pairs_dataframe)} linked pairs have a correlation'))
	fwrite(result_dataframe, outfile, sep='\t', compress='gzip')
}
