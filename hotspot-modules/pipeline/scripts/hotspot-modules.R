#################################################################
#################################################################
############### Hotspot modules - R Support #################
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
suppressPackageStartupMessages(require(arrow))
suppressPackageStartupMessages(require(cluster))
suppressPackageStartupMessages(require(gprofiler2))
suppressPackageStartupMessages(require(enrichR))

#######################################################
#######################################################
########## S3. Cluster metrics
#######################################################
#######################################################

#############################################
########## 1. Evaluate cluster metrics
#############################################

evaluate_cluster_metrics <- function(infiles, outfile) {

	# Separate inputs
	z_matrix_file <- infiles[1]
	module_dir <- infiles[2]

	# Read Z matrix
	cat('Reading Z matrix...\n')
	z_df <- arrow::read_parquet(z_matrix_file)
	gene_names <- setdiff(colnames(z_df), 'index')
	z_mat <- as.matrix(z_df[, gene_names])
	rownames(z_mat) <- gene_names
	colnames(z_mat) <- gene_names
	n_genes_total <- length(gene_names)
	cat(glue('  {n_genes_total} genes loaded.\n\n'))

	# Pre-compute dissimilarity matrix (max(Z) - Z so higher Z = lower distance)
	cat('Pre-computing dissimilarity matrix...\n')
	z_max <- max(z_mat)
	diss_mat <- z_max - z_mat
	diag(diss_mat) <- 0
	diss_dist <- as.dist(diss_mat)
	cat('  Done.\n\n')

	# Get all module annotation files
	module_files <- list.files(module_dir, pattern = '-modules-min_genes_.*\\.csv$', full.names = TRUE)
	module_files <- module_files[!grepl('gene_order', module_files)]
	cat(glue('Computing metrics for {length(module_files)} parameter combinations...\n\n'))

	# Compute metrics per combination
	metrics_list <- lapply(module_files, function(f) {

		fname <- basename(f)
		min_genes <- as.integer(gsub('.*min_genes_(\\d+).*', '\\1', fname))
		core_only <- grepl('core_only_true', fname)

		# Read cluster assignments
		modules_df <- fread(f)
		labels <- modules_df[match(gene_names, gene_name), module]

		# Module size stats
		module_sizes <- table(labels)
		n_modules      <- length(module_sizes)
		mean_module_size <- mean(module_sizes)
		sd_module_size   <- sd(module_sizes)
		min_module_size  <- min(module_sizes)
		max_module_size  <- max(module_sizes)
		cv_module_size   <- sd_module_size / mean_module_size

		# Intra vs inter module Z scores — exclude unassigned (-1) genes
		assigned <- as.character(labels) != '-1'
		labels_a  <- labels[assigned]
		z_mat_a   <- z_mat[assigned, assigned]
		intra_mask <- outer(labels_a, labels_a, '==')
		diag(intra_mask) <- FALSE
		inter_mask <- outer(labels_a, labels_a, '!=')
		mean_intra_z   <- mean(z_mat_a[intra_mask])
		median_intra_z <- median(z_mat_a[intra_mask])
		mean_inter_z   <- mean(z_mat_a[inter_mask])
		intra_inter_ratio <- ifelse(mean_inter_z != 0, mean_intra_z / mean_inter_z, NA_real_)

		# Per-module median intra-Z (size-robust)
		mod_genes   <- split(which(assigned), labels_a)
		per_mod_med <- vapply(mod_genes, function(idx) {
			if (length(idx) < 2) return(NA_real_)
			z_sub <- z_mat_a[idx, idx]
			median(z_sub[upper.tri(z_sub)])
		}, numeric(1))
		mean_of_median_intra_z <- mean(per_mod_med, na.rm = TRUE)

		# Silhouette
		label_ints <- as.integer(factor(labels))
		sil <- cluster::silhouette(label_ints, dist = diss_dist)
		sil_width <- sil[, 'sil_width']
		silhouette_mean   <- mean(sil_width)
		silhouette_median <- median(sil_width)

		# Per-module silhouette
		module_sil_means <- tapply(sil_width, labels, mean)
		n_negative_sil_modules <- sum(module_sil_means < 0)
		min_module_sil <- min(module_sil_means)
		max_module_sil <- max(module_sil_means)

		cat(glue('  {fname}: {n_modules} modules | sil={round(silhouette_mean, 4)} | intra_z={round(mean_intra_z, 2)} | median_intra_z={round(median_intra_z, 2)} | inter_z={round(mean_inter_z, 2)}\n\n\n'))

		data.frame(
			filename                = fname,
			min_genes               = min_genes,
			core_only               = core_only,
			n_modules               = n_modules,
			n_genes_total           = n_genes_total,
			mean_module_size        = mean_module_size,
			sd_module_size          = sd_module_size,
			min_module_size         = min_module_size,
			max_module_size         = max_module_size,
			cv_module_size          = cv_module_size,
			silhouette_mean         = silhouette_mean,
			silhouette_median       = silhouette_median,
			n_negative_sil_modules  = n_negative_sil_modules,
			min_module_sil          = min_module_sil,
			max_module_sil          = max_module_sil,
			mean_intra_z            = mean_intra_z,
			median_intra_z          = median_intra_z,
			mean_of_median_intra_z  = mean_of_median_intra_z,
			mean_inter_z            = mean_inter_z,
			intra_inter_ratio       = intra_inter_ratio
		)
	})

	# Combine and sort
	metrics_df <- bind_rows(metrics_list) %>%
		arrange(min_genes, core_only)

	# Write
	fwrite(metrics_df, outfile)
	cat(glue('\nWritten: {outfile}\n'))
}


#############################################
########## 1. Get module table
#############################################

get_module_table <- function(infiles, outfile) {

	# Get cell type
	cell_type <- gsub('.*/(..)-.*', '\\1', outfile)

	# Read supermodules
	supermodule_dataframe <- fread(infiles[1]) %>%
		rename(gene_name=index, hotspot_supermodule=module)

	# Read submodules
	submodule_dataframe <- fread(infiles[2]) %>%
		rename(gene_name=index, hotspot_submodule=module)

	# Calculate supermodule sizes
	supermodule_size_dataframe <- supermodule_dataframe %>%
		filter(hotspot_supermodule != 'module_-1') %>%
		group_by(hotspot_supermodule) %>%
		summarise(supermodule_size=n()) %>%
		mutate(supermodule_number=as.numeric(gsub('module_', '', hotspot_supermodule))) %>%
		arrange(-supermodule_size, supermodule_number) %>%
		mutate(rank=1:n(), supermodule=glue('{cell_type}-{rank}')) %>%
		select(-rank)

	# Calculate submodule sizes
	submodule_size_dataframe <- submodule_dataframe %>%
		filter(hotspot_submodule != 'module_-1') %>%
		group_by(hotspot_submodule) %>%
		summarise(submodule_size=n()) %>%
		mutate(submodule_number=as.numeric(gsub('module_', '', hotspot_submodule))) %>%
		arrange(-submodule_size, submodule_number) %>%
		mutate(rank=1:n())

	# Merge and get numbers
	merged_dataframe <- supermodule_dataframe %>%
		left_join(submodule_dataframe, by='gene_name') %>%
		select(hotspot_supermodule, hotspot_submodule) %>%
		distinct %>% 
		left_join(supermodule_size_dataframe, by='hotspot_supermodule') %>%
		left_join(submodule_size_dataframe, by='hotspot_submodule') %>%
		group_by(hotspot_supermodule) %>%
		arrange(supermodule, -submodule_size) %>%
		mutate(submodule_rank=1:n(), submodule=glue('{supermodule}.{submodule_rank}')) %>%
		select(hotspot_supermodule, hotspot_submodule, supermodule, submodule) %>%
		mutate(supermodule=ifelse(hotspot_supermodule=='module_-1', 'unassigned', supermodule),
			submodule=ifelse(hotspot_supermodule=='module_-1' | hotspot_submodule=='module_-1', 'unassigned', submodule))

	# Get final result
	result_dataframe <- supermodule_dataframe %>%
		left_join(submodule_dataframe, by='gene_name') %>%
		left_join(merged_dataframe, by=c('hotspot_supermodule', 'hotspot_submodule'))

	# Write
	fwrite(result_dataframe, outfile, sep='\t')
}

#############################################
########## . Get module colors
#############################################

get_module_colors <- function(infile, outfileRoot) {
	require(MetBrewer)
	require(ggplot2)

	# Read module annotations
	module_dataframe <- fread(infile)

	# Build annotation dataframe preserving file order
	ann_df <- module_dataframe %>%
		select(gene_name, supermodule, submodule) %>%
		column_to_rownames('gene_name')

	# Get unique supermodules (unassigned last)
	supermodules <- unique(module_dataframe$supermodule)
	assigned_supers <- sort(setdiff(supermodules, 'unassigned'))
	n_super <- length(assigned_supers)

	# Get submodule-parent mapping
	submodule_parent_dataframe <- module_dataframe %>%
		select(supermodule, submodule) %>%
		distinct()

	# Loop over seeds and save color table + plot
	for (i in 1:50) {

		# Set seed
		set.seed(i)

		# Assign distinct colors to supermodules; unassigned = white
		palette_base <- met.brewer('Signac', n = n_super) %>% sample
		super_colors <- setNames(c(palette_base, '#FFFFFF'), c(assigned_supers, 'unassigned'))

		# Assign submodule colors: same hue as parent, random alpha; unassigned = white
		sub_colors <- sapply(submodule_parent_dataframe$submodule, function(sm) {
			parent <- submodule_parent_dataframe$supermodule[submodule_parent_dataframe$submodule == sm][1]
			alpha <- if (sm == 'unassigned') 1.0 else runif(1, 0.30, 0.85)
			col_rgb <- col2rgb(super_colors[parent])
			rgb(col_rgb[1], col_rgb[2], col_rgb[3], alpha = alpha * 255, maxColorValue = 255)
		})
		sub_colors <- setNames(sub_colors, submodule_parent_dataframe$submodule)

		# Build color table and write
		color_dataframe <- submodule_parent_dataframe %>%
			mutate(supermodule_color = super_colors[supermodule],
				   submodule_color   = sub_colors[submodule])
		outfile_tsv <- glue(outfileRoot)
		fwrite(color_dataframe, outfile_tsv, sep = '\t')

		# Build tidy annotation dataframe for ggplot
		ann_plot_dataframe <- ann_df %>%
			rownames_to_column('gene') %>%
			mutate(position = seq_len(n())) %>%
			pivot_longer(c(supermodule, submodule), names_to = 'level', values_to = 'module') %>%
			mutate(level = factor(level, levels = c('supermodule', 'submodule')))

		# Plot annotation bars
		all_colors <- c(super_colors, sub_colors)
		annotation_plot <- ggplot(ann_plot_dataframe, aes(x = position, y = level, fill = module)) +
			geom_tile() +
			scale_fill_manual(values = all_colors) +
			scale_y_discrete(expand = c(0, 0)) +
			scale_x_continuous(expand = c(0, 0)) +
			theme_minimal(base_size = 12) +
			theme(
				axis.text.x  = element_blank(),
				axis.ticks.x = element_blank(),
				axis.text.y  = element_blank(),
				axis.ticks.y = element_blank(),
				panel.grid   = element_blank(),
				legend.position = 'none'
			) + labs(x=NULL, y=NULL, title=NULL)

		# Save plot
		outfile_pdf <- gsub('\\.tsv$', '.pdf', outfile_tsv)
		ggsave(outfile_pdf, annotation_plot, width = 12, height = 1.5, dpi = 150)
		cat(glue('Seed {i}: written {outfile_pdf}\n\n'))
	}
}

#######################################################
#######################################################
########## S4. gProfiler enrichment
#######################################################
#######################################################

#############################################
########## 1. Run gProfiler modules
#############################################

run_gprofiler_modules <- function(infile, outfile) {

	# Parse module level from outfile name (supermodule or submodule)
	module_level <- sub('.*-gprofiler_(.*)\\.tsv$', '\\1', basename(outfile))

	# Read module table
	module_dataframe <- fread(infile, sep = '\t')

	cat(glue('Running gProfiler for {module_level}s...\n\n'))

	# Background: all genes in the universe
	background_genes <- unique(module_dataframe$gene_name)

	if (module_level == 'supermodule') {

		# Query: one gene list per supermodule
		query_list <- module_dataframe %>%
			filter(supermodule != 'unassigned') %>%
			group_by(supermodule) %>%
			summarise(genes = list(unique(gene_name)), .groups = 'drop') %>%
			{ setNames(.$genes, .$supermodule) }

		cat(glue('  {length(query_list)} supermodules | {length(background_genes)} background genes\n\n'))

		# Run gProfiler
		gprofiler_result <- gost(
			query             = query_list,
			organism          = 'hsapiens',
			ordered_query     = FALSE,
			multi_query       = FALSE,
			significant       = TRUE,
			exclude_iea       = TRUE,
			measure_underrepresentation = FALSE,
			evcodes           = TRUE,
			# sources           = c('GO:BP', 'KEGG', 'REAC'),
			correction_method = 'fdr',
			user_threshold    = 0.05,
			custom_bg         = background_genes
		)

		# Extract results
		if (is.null(gprofiler_result)) {
			result_dataframe <- data.frame()
			cat('No significant enrichments found.\n')
		} else {
			result_dataframe <- gprofiler_result$result# %>%
				# dplyr::select(
				# 	query, source, term_id, term_name,
				# 	p_value, significant, term_size, query_size,
				# 	intersection_size, precision, recall,
				# 	parents, evidence_codes, intersection
				# )# %>%
				# rename(supermodule = query) %>%
				# arrange(supermodule, p_value)
		}

	} else {

		# Query: one gene list per submodule
		query_list <- module_dataframe %>%
			filter(submodule != 'unassigned') %>%
			group_by(submodule) %>%
			summarise(genes = list(unique(gene_name)), .groups = 'drop') %>%
			{ setNames(.$genes, .$submodule) }

		# Submodule -> supermodule lookup for annotating results
		submodule_parent <- module_dataframe %>%
			filter(submodule != 'unassigned') %>%
			select(submodule, supermodule) %>%
			distinct()

		cat(glue('  {length(query_list)} submodules | {length(background_genes)} background genes\n\n'))

		# Run gProfiler
		gprofiler_result <- gost(
			query             = query_list,
			organism          = 'hsapiens',
			ordered_query     = FALSE,
			multi_query       = FALSE,
			significant       = TRUE,
			exclude_iea       = TRUE,
			measure_underrepresentation = FALSE,
			evcodes           = TRUE,
			# sources           = c('GO:BP', 'KEGG', 'REAC'),
			correction_method = 'fdr',
			user_threshold    = 0.05,
			custom_bg         = background_genes
		)

		# Extract results
		if (is.null(gprofiler_result)) {
			result_dataframe <- data.frame()
			cat('No significant enrichments found.\n')
		} else {
			result_dataframe <- gprofiler_result$result# %>%
				# dplyr::select(
				# 	query, source, term_id, term_name,
				# 	p_value, significant, term_size, query_size,
				# 	intersection_size, precision, recall,
				# 	parents, evidence_codes, intersection
				# ) %>%
				# rename(submodule = query) %>%
				# left_join(submodule_parent, by = 'submodule') %>%
				# relocate(supermodule, submodule) %>%
				# arrange(supermodule, submodule, p_value)
		}

	}

	# Write
	fwrite(result_dataframe, outfile, sep = '\t')
	cat(glue('\nWritten: {outfile}\n'))
}

#############################################
########## 2. Run gProfiler on raw Hotspot modules
#############################################

run_gprofiler_raw_modules <- function(infile, outfile) {

	# Read raw Hotspot module assignments (module_-1 = unassigned)
	module_dataframe <- fread(infile) %>%
		rename(gene_name = index)

	# Background: all genes tested by Hotspot, including unassigned
	background_genes <- unique(module_dataframe$gene_name)

	# Query: one gene list per module
	query_list <- module_dataframe %>%
		filter(module != 'module_-1') %>%
		group_by(module) %>%
		summarise(genes = list(unique(gene_name)), .groups = 'drop') %>%
		{ setNames(.$genes, .$module) }

	cat(glue('Running gProfiler for {length(query_list)} modules | {length(background_genes)} background genes\n\n'))

	# Run gProfiler (keep non-significant terms so every module can be scored on a given term; GO:BP only to keep the response manageable)
	gprofiler_result <- gost(
		query             = query_list,
		organism          = 'hsapiens',
		ordered_query     = FALSE,
		multi_query       = FALSE,
		significant       = FALSE,
		exclude_iea       = TRUE,
		measure_underrepresentation = FALSE,
		evcodes           = TRUE,
		sources           = 'GO:BP',
		correction_method = 'fdr',
		user_threshold    = 0.05,
		custom_bg         = background_genes
	)

	# Extract results
	if (is.null(gprofiler_result)) {
		result_dataframe <- data.frame()
		cat('No enrichments returned.\n')
	} else {
		result_dataframe <- gprofiler_result$result %>%
			rename(module = query) %>%
			select(-parents, -evidence_codes) %>%
			arrange(module, p_value)
	}

	# Write
	fwrite(result_dataframe, outfile, sep = '\t')
	cat(glue('\nWritten: {outfile}\n'))
}

#######################################################
#######################################################
########## S5. Enrichr enrichment
#######################################################
#######################################################

#############################################
########## 1. Run Enrichr modules
#############################################

run_enrichr_modules <- function(infile, outfile) {

	# Parse module level from outfile name (supermodule or submodule)
	module_level <- sub('.*-enrichr_(.*)\\.tsv$', '\\1', basename(outfile))

	# Read module table
	module_dataframe <- fread(infile, sep = '\t')

	cat(glue('Running Enrichr for {module_level}s...\n\n'))

	# Databases
	setEnrichrSite('Enrichr')
	dbs <- c('GO_Biological_Process_2026', 'GO_Cellular_Component_2026', 'GO_Molecular_Function_2026', 'KEGG_2026', 'Reactome_Pathways_2024', 'WikiPathways_2024_Human', 'ChEA_2022', 'PerturbSeq_ReplogleK562', 'PerturbSeq_ReplogleRPE1')

	if (module_level == 'supermodule') {

		# Query: one gene list per supermodule
		query_list <- module_dataframe %>%
			filter(supermodule != 'unassigned') %>%
			group_by(supermodule) %>%
			summarise(genes = list(unique(gene_name)), .groups = 'drop') %>%
			{ setNames(.$genes, .$supermodule) }

		cat(glue('  {length(query_list)} supermodules\n\n'))

		# Run Enrichr per supermodule
		result_list <- lapply(names(query_list), function(sm) {
			genes <- query_list[[sm]]
			cat(glue('  {sm}: {length(genes)} genes\n'))
			enrichr(genes, dbs) %>%
				Filter(function(x) nrow(x) > 0, .) %>%
				bind_rows(.id = 'source') %>%
				mutate(supermodule = sm)
		})

		result_dataframe <- bind_rows(result_list)

		if (nrow(result_dataframe) == 0) {
			cat('No enrichment results.\n')
		} else {
			result_dataframe <- result_dataframe %>%
				rename(term_name = Term, p_value = P.value, adj_p_value = Adjusted.P.value,
					   odds_ratio = Odds.Ratio, combined_score = Combined.Score,
					   overlap = Overlap, genes = Genes) %>%
				filter(adj_p_value <= 0.05) %>%
				relocate(supermodule) %>%
				arrange(supermodule, source, adj_p_value)
		}

	} else {

		# Query: one gene list per submodule
		query_list <- module_dataframe %>%
			filter(submodule != 'unassigned') %>%
			group_by(submodule) %>%
			summarise(genes = list(unique(gene_name)), .groups = 'drop') %>%
			{ setNames(.$genes, .$submodule) }

		# Submodule -> supermodule lookup for annotating results
		submodule_parent <- module_dataframe %>%
			filter(submodule != 'unassigned') %>%
			select(submodule, supermodule) %>%
			distinct()

		cat(glue('  {length(query_list)} submodules\n\n'))

		# Run Enrichr per submodule
		result_list <- lapply(names(query_list), function(sm) {
			genes <- query_list[[sm]]
			cat(glue('  {sm}: {length(genes)} genes\n'))
			enrichr(genes, dbs) %>%
				Filter(function(x) nrow(x) > 0, .) %>%
				bind_rows(.id = 'source') %>%
				mutate(submodule = sm)
		})

		result_dataframe <- bind_rows(result_list)

		if (nrow(result_dataframe) == 0) {
			cat('No enrichment results.\n')
		} else {
			result_dataframe <- result_dataframe %>%
				rename(term_name = Term, p_value = P.value, adj_p_value = Adjusted.P.value,
					   odds_ratio = Odds.Ratio, combined_score = Combined.Score,
					   overlap = Overlap, genes = Genes) %>%
				filter(adj_p_value <= 0.05) %>%
				left_join(submodule_parent, by = 'submodule') %>%
				relocate(supermodule, submodule) %>%
				arrange(supermodule, submodule, source, adj_p_value)
		}

	}

	# Write
	fwrite(result_dataframe, outfile, sep = '\t')
	cat(glue('\nWritten: {outfile}\n'))
}


#######################################################
#######################################################
########## S6. Enrichment summary
#######################################################
#######################################################

#############################################
########## 1. Collate enrichment
#############################################

collate_enrichment <- function(infiles, outfile) {

	# Helper: read one enrichment file into (module_level, supermodule, submodule, terms)
	read_terms <- function(f) {
		module_level <- sub('.*-(gprofiler|enrichr)_(.*)\\.tsv$', '\\2', basename(f))
		df <- fread(f, sep = '\t') %>% filter(grepl('^GO', source))
		if (nrow(df) == 0) return(NULL)
		if (module_level == 'supermodule') {
			df %>%
				arrange(p_value) %>%
				group_by(supermodule) %>%
				summarise(terms = paste(term_name[!duplicated(term_name)], collapse = ';'), .groups = 'drop') %>%
				mutate(module_level = 'supermodule', submodule = NA_character_)
		} else {
			df %>%
				arrange(p_value) %>%
				group_by(supermodule, submodule) %>%
				summarise(terms = paste(term_name[!duplicated(term_name)], collapse = ';'), .groups = 'drop') %>%
				mutate(module_level = 'submodule')
		}
	}

	# Collapse terms per tool
	gprofiler_terms <- infiles[grepl('gprofiler', infiles)] %>%
		lapply(read_terms) %>%
		bind_rows() %>%
		rename(gprofiler_terms = terms)

	enrichr_terms <- infiles[grepl('enrichr', infiles)] %>%
		lapply(read_terms) %>%
		bind_rows() %>%
		rename(enrichr_terms = terms)

	# Join and order columns
	result_dataframe <- gprofiler_terms %>%
		full_join(enrichr_terms, by = c('module_level', 'supermodule', 'submodule')) %>%
		relocate(module_level, supermodule, submodule, gprofiler_terms, enrichr_terms) %>%
		arrange(module_level, supermodule, submodule)

	# Write
	fwrite(result_dataframe, outfile, sep = '\t')
	cat(glue('Written: {outfile}\n'))
}

#############################################
########## 4. Pathway enrichment from GMT
#############################################

# run_module_enrichment <- function(infiles, outfile) {
	
# }