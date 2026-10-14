#################################################################
#################################################################
############### TF PerturbSeq Regression - R Support #################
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

get_active_guides <- function(infile, outfile) {

    # Read
    active_dataframe <- fread(infile, header=TRUE) %>% 
            mutate(gRNA='gRNA') %>% 
            pivot_longer(-gRNA, values_to = 'gRNA_id') %>%
            mutate(cell_type=gsub('.*/(..)-.*', '\\1', outfile), threshold=as.numeric(gsub('.*th_(.*)_on_target_guides.csv', '\\1', infile)), gene_name=gsub('(.*?)_.*', '\\1', gRNA_id)) %>%
            filter(gRNA_id!='') %>%
            select(gRNA_id, gene_name, cell_type, threshold)

    # write
    fwrite(active_dataframe, outfile)
}


#############################################
########## 2. Classify guides
#############################################

classify_active_guides <- function(infiles, outfile) {

    # Read both cell types, pivot to binary ES/DE columns, then classify
    classification_dataframe <- lapply(infiles, fread) %>%
        bind_rows %>%
        select(gRNA_id, cell_type) %>%
        distinct() %>%
        group_by(gRNA_id) %>%
        mutate(classification = paste0(rev(sort(cell_type)), collapse = '_')) %>%
        ungroup() %>%
        distinct(gRNA_id, .keep_all = TRUE) %>%
        select(gRNA_id, classification)

    # Write
    fwrite(classification_dataframe, outfile, sep='\t')
}

#############################################
########## 3.
#############################################

cluster_active_guides <- function(infiles, outfile) {

    # Library
    suppressPackageStartupMessages(require(pheatmap))
    suppressPackageStartupMessages(require(RColorBrewer))

    ### Correlations
    # Read
    correlation_matrix <- fread(infiles[1]) %>%
        column_to_rownames('gene_ids') %>%
        as.matrix

    # Get distance
    distance_object <- as.dist(1-correlation_matrix)

    # Cluster
    clustering_object <- hclust(distance_object, method='average')

    # Prepare
    heatmap_matrix <- correlation_matrix
    diag(heatmap_matrix) <- 0

    # Save to rda
    save(clustering_object, heatmap_matrix, file=outfile)

    ### Annotations
    # Read TF annotations
    lambert_dataframe <- fread(infiles[2]) %>%
        select(gene_name=Name, DBD, is_TF)

    # Read active guide classifications
    active_label_dataframe <- fread(infiles[3]) %>%
        select(gRNA_id, active_in=classification)

    # Process annotations
    selected_domains <- c('ZF', 'HMG/Sox', 'Forkhead', 'MBD', 'Myb/SANT', 'Homeodomain', 'ARID/BRIGHT', 'CxxC', 'Grainyhead', 'Unknown')
    annotation_dataframe <- data.frame(gRNA_id=rownames(correlation_matrix)) %>%
        mutate(gene_name=gsub('(.*?)_.*', '\\1', gRNA_id)) %>%
        left_join(lambert_dataframe, by='gene_name') %>%
        replace_na(list(DBD='Unknown')) %>%
        group_by(DBD) %>% 
        mutate(n=n()) %>%
        ungroup %>%
        mutate(
            DBD_condensed=gsub('.* (..)', '\\1', gsub('(.*?);.*', '\\1', DBD)),
            DBD_v2=gsub('.* (..)', '\\1', ifelse(n>8, DBD, 'Other')),
            DBD_v3=ifelse(DBD_condensed %in% selected_domains, DBD_condensed, 'Other')
        ) %>% left_join(active_label_dataframe, by='gRNA_id')

    # Set colors
    anno_colors <- list(active_in=c('ES'='#4A8261', 'DE'='#CD4C1F', 'ES_DE'='#DD9E1D'))
    anno_colors$DBD_v3 <- c(
        'ZF'='#77B0B0',
        'HMG/Sox'='#D8443D',
        'Homeodomain'='#206E9C',
        'Myb/SANT'='#DE5A7B',
        'MBD'='#CC91A3',
        'Forkhead'='#FE9B01',
        'Grainyhead'='#633272',
        'ARID/BRIGHT'='#F4C40E',
        'CxxC'='#93C050',
        'Other'='grey90',
        'Unknown'='white'
    )

    # Loop
    for (max_val in seq(0.1, 0.5, by=0.05)) {
        hm <- pheatmap(
            heatmap_matrix,
            show_rownames=FALSE,
            show_colnames=FALSE,
            cluster_cols=clustering_object,
            cluster_rows=clustering_object,
            color = colorRampPalette(rev(brewer.pal(n = 7, name = "RdBu")))(100),
            breaks = seq(-max_val, max_val, length.out=100),
            annotation_row=annotation_dataframe %>% select(gRNA_id, DBD_v3, active_in) %>% column_to_rownames('gRNA_id'),
            annotation_colors=anno_colors,
            filename=gsub('.rda', glue('_heatmap_max_val_{sprintf("%.2f", max_val)}.pdf'), outfile),
            height=5.5, width=6
        )

        hm <- pheatmap(
            heatmap_matrix,
            show_rownames=TRUE,
            show_colnames=FALSE,
            cluster_cols=clustering_object,
            cluster_rows=clustering_object,
            fontsize_row=4,
            color = colorRampPalette(rev(brewer.pal(n = 7, name = "RdBu")))(100),
            breaks = seq(-max_val, max_val, length.out=100),
            annotation_row=annotation_dataframe %>% select(gRNA_id, DBD_v3, active_in) %>% column_to_rownames('gRNA_id'),
            annotation_colors=anno_colors,
            filename=gsub('.rda', glue('_heatmap_max_val_{sprintf("%.2f", max_val)}_rownames.pdf'), outfile),
            height=15, width=6
        )
    }

    ### Triangular heatmap
    suppressPackageStartupMessages(require(ggplot2))
    suppressPackageStartupMessages(require(patchwork))

    # Reorder matrix by clustering
    ordered_labels <- clustering_object$labels[clustering_object$order]
    ordered_matrix <- heatmap_matrix[ordered_labels, ordered_labels]

    # Long format, upper triangle only (row_idx <= col_idx)
    tri_df <- ordered_matrix %>%
        as.data.frame() %>%
        rownames_to_column('row') %>%
        pivot_longer(-row, names_to='col', values_to='value') %>%
        mutate(
            row=factor(row, levels=ordered_labels),
            col=factor(col, levels=ordered_labels),
            row_idx=as.integer(row),
            col_idx=as.integer(col)
        ) %>%
        filter(row_idx >= col_idx)

    # Annotation sidebar data aligned to heatmap row order
    anno_sidebar <- annotation_dataframe %>%
        select(gRNA_id, DBD_v3, active_in) %>%
        mutate(gRNA_id=factor(gRNA_id, levels=rev(ordered_labels)))

    anno_strip_theme <- theme_minimal(base_size=8) +
        theme(
            axis.text=element_blank(),
            axis.title=element_blank(),
            axis.ticks=element_blank(),
            panel.grid=element_blank(),
            legend.position='bottom',
            plot.margin=margin(0, 0, 0, 0)
        )

    p_dbd <- ggplot(anno_sidebar, aes(x='DBD', y=gRNA_id, fill=DBD_v3)) +
        geom_tile() +
        scale_fill_manual(values=anno_colors$DBD_v3, name='DBD', na.value='grey80') +
        anno_strip_theme

    p_active <- ggplot(anno_sidebar, aes(x='Active in', y=gRNA_id, fill=active_in)) +
        geom_tile() +
        scale_fill_manual(values=anno_colors$active_in, name='Active in', na.value='grey80') +
        anno_strip_theme

    for (max_val in seq(0.1, 0.5, by=0.05)) {
        p_heatmap <- ggplot(tri_df, aes(x=col, y=factor(row, levels=rev(ordered_labels)),
                                fill=pmax(pmin(value, max_val), -max_val))) +
            geom_tile() +
            scale_fill_distiller(palette='RdBu', limits=c(-max_val, max_val), name='Correlation') +
            theme_minimal(base_size=8) +
            theme(
                axis.text=element_blank(),
                axis.title=element_blank(),
                axis.ticks=element_blank(),
                panel.grid=element_blank(),
                legend.position='bottom',
                plot.margin=margin(0, 0, 0, 0)
            ) +
            coord_fixed()

        p <- p_heatmap + p_dbd + p_active +
            plot_layout(widths=c(10, 0.5, 0.5))

        ggsave(
            gsub('.rda', glue('_heatmap_max_val_{sprintf("%.2f", max_val)}_triangular.pdf'), outfile),
            p, height=5.5, width=6.5
        )
    }

}

#######################################################
#######################################################
########## S3. GSEA
#######################################################
#######################################################

#############################################
########## 1. Get coefficient matrices
#############################################

get_regression_coefficients <- function(infiles, outfile) {

    # Library
    require(rhdf5)

    # Read
    coefficient_matrix <- h5read(infiles[1], "/coefs/block0_values")
    rownames(coefficient_matrix) <- h5read(infiles[1], "/coefs/axis0")
    colnames(coefficient_matrix) <- h5read(infiles[1], "/coefs/axis1")

    # Read active guides
    active_guides <- fread(infiles[2])$gRNA_id

    # Subset to active guides
    active_coefficient_matrix <- coefficient_matrix[, active_guides]

    # Write to QS
    qs::qsave(active_coefficient_matrix, outfile)
    qs::qsave(coefficient_matrix, gsub('active', 'all', outfile))

}


#############################################
########## 2. Hotspot gene sets
#############################################

get_hotspot_genesets <- function(infile, outfile) {

    # Read
    module_dataframe <- fread(infile)

    # Prepare geneset dataframe (submodules only)
    geneset_dataframe <- module_dataframe %>% select(gene_name, gene_set=submodule) %>% filter(gene_set != 'unassigned')

    # Write
    fwrite(geneset_dataframe, outfile, sep='\t')
}

get_es_hotspot_genesets <- function(infile, outfile) {

    # Read
    module_dataframe <- fread(infile)

    # Prepare geneset dataframe, prefixing ES so module IDs don't clash with DE ones
    geneset_dataframe <- module_dataframe %>% select(gene_name=index, gene_set=module) %>% mutate(gene_set=paste0('ES-', gene_set))

    # Write
    fwrite(geneset_dataframe, outfile, sep='\t')
}

#############################################
########## 3. Mfuzz gene sets
#############################################

get_mfuzz_genesets <- function(infiles, outfile) {

    # Library
    require(rhdf5)

    # Parse k and top_n from outfile name e.g. ..._k7_top300.tsv
    selected_k <- as.integer(sub('.*_k(\\d+)_top.*', '\\1', basename(outfile)))
    top_n      <- as.integer(sub('.*_top(\\d+)_.*.tsv$', '\\1', basename(outfile)))
    filtering_type <- gsub('.*_(.*?).tsv', '\\1', basename(outfile))

    # Read cluster membership file
    membership_dataframe <- fread(infiles[1], sep = '\t')

    # Derive dataset label from the membership filename (e.g. ESC_DE, NE_differentiation)
    dataset_label <- sub('-gene_clustering_data.*', '', basename(infiles[1]))

    # Read genes for each cell type
    hdf5_files <- infiles[grepl("hdf", infiles)]
    names(hdf5_files) <- gsub(".*regression_v2/(DE|ES)_coefs.hdf", "\\1", hdf5_files)
    celltype_genes <- lapply(hdf5_files, function(x) h5read(x, "/coefs/axis0"))
    celltype_genes$unfiltered <- membership_dataframe$gene_name

    # Take top N genes per cluster by membership score
    gene_set_dataframe <- membership_dataframe %>%
        filter(gene_name != '' & !is.na(gene_name) & gene_name %in% celltype_genes[[filtering_type]]) %>%
        arrange(cluster, desc(membership_score)) %>%
        group_by(cluster) %>%
        slice_head(n = top_n) %>%
        ungroup() %>%
        mutate(gene_set = glue('{dataset_label}-mfuzz_k{selected_k}-cluster_{cluster}')) %>%
        dplyr::select(gene_name, gene_set) %>%
        arrange(gene_set, gene_name)

    message(glue(
        'k={selected_k}, top_n={top_n}: ',
        '{nrow(gene_set_dataframe)} genes across {n_distinct(gene_set_dataframe$gene_set)} clusters'
    ))

    # Write
    fwrite(gene_set_dataframe, outfile, sep = '\t')

}

#############################################
########## 4. GMT gene sets
#############################################

format_gmt_files <- function(infile, outfile) {

    # Read file
    lines <- readLines(infile)
    
    # Pivot
    geneset_dataframe <- lapply(lines, function(ln) {
        fields <- strsplit(ln, "\t")[[1]]
        data.table(gene_name = fields[-(1:2)], gene_set = fields[1])
    }) %>% bind_rows

    # Write
    fwrite(geneset_dataframe, outfile, sep='\t')
}

#############################################
########## 4b. MSigDB gene sets
#############################################

get_msigdb_genesets <- function(infile, outfile, additional_params) {

    # Library
    suppressPackageStartupMessages(require(msigdbr))

    # Get
    msigdb_dataframe <- msigdbr(species='Homo sapiens', collection='C2', subcollection='CGP') %>%
        filter(gs_name %in% additional_params)
    message(glue('MSigDB {unique(msigdb_dataframe$db_version)}'))

    # Prepare geneset dataframe
    geneset_dataframe <- msigdb_dataframe %>%
        transmute(gene_name=gene_symbol, gene_set=gs_name) %>%
        distinct()

    # Write
    fwrite(geneset_dataframe, outfile, sep='\t')

}

#############################################
########## 5. Run GSEA
#############################################

run_gsea <- function(infiles, outfile) {

    # Library
    require(fgsea)

    # Read coefficients
    coefficient_matrix <- qs::qread(infiles[1])

    # Read gene set
    geneset_dataframe <- fread(infiles[2])
    genesets <- split(geneset_dataframe$gene_name, geneset_dataframe$gene_set)

    # Seed
    set.seed(42)

    # Run fgsea, removing each gRNA's on-target gene from its signature
    gsea_results <- sapply(colnames(coefficient_matrix), function(gRNA_id) {
        target_gene <- gsub('(.*?)_.*', '\\1', gRNA_id)
        x <- coefficient_matrix[, gRNA_id]
        x <- x[names(x) != target_gene]
        fgsea(pathways = genesets, stats = sort(x, decreasing=FALSE), minSize  = 9, maxSize  = 5000, eps=0)#, nPermSimple = 100000)
    }, simplify=FALSE)

    # Get dataframe
    result_dataframe <- lapply(names(gsea_results), function(x) {
        gsea_results[[x]] %>% mutate(gRNA_id=x) %>% select(-leadingEdge)
    }) %>% bind_rows %>% arrange(pval)

    # Write
    fwrite(result_dataframe, file=outfile, sep='\t')

    # Print warnings
    warnings()

}

#######################################################
#######################################################
########## S4. DEGs
#######################################################
#######################################################

#############################################
########## 1. Melt
#############################################

get_differential_genes <- function(infiles, outfile) {

    # Library
    require(rhdf5)

    # Loop
    deg_dataframe <- lapply(infiles, function(x) {

        # Get parameter
        parameter <- gsub('.*/.._(.*?)s.hdf', '\\1', x)

        # Read
        value_matrix <- h5read(x, glue("/{parameter}s/block0_values"))
        rownames(value_matrix) <- h5read(x, glue("/{parameter}s/axis0"))
        colnames(value_matrix) <- h5read(x, glue("/{parameter}s/axis1"))

        # Adjust p-values
        if (parameter == 'adj_p') {

            # Non-adjusted
            padj_dataframe <- value_matrix %>%
                as.data.frame %>%
                rownames_to_column('gene_id') %>% 
                pivot_longer(-gene_id, names_to='gRNA', values_to='value') %>% 
                mutate(parameter='padj')


        } else if (parameter == 'coef') {
                
            # Convert
            result_dataframe <- value_matrix %>%
                as.data.frame %>%
                rownames_to_column('gene_id') %>% 
                pivot_longer(-gene_id, names_to='gRNA', values_to='value') %>% 
                mutate(parameter=parameter)

        }

    }) %>% bind_rows %>% pivot_wider(id_cols=c('gene_id', 'gRNA'), names_from='parameter', values_from='value')

    # Write
    qs::qsave(deg_dataframe, outfile)

}

#############################################
########## 2. Get DEG counts
#############################################

count_degs <- function(infile, outfile) {

    # Read DEG data
    count_dataframe <- qs::qread(infile) %>%
        filter(padj < 0.05 & coef != 0) %>%
        mutate(direction=ifelse(coef > 0, 'up', 'down')) %>%
        group_by(gRNA, direction) %>%
        tally %>%
        pivot_wider(id_cols='gRNA', names_from='direction', values_from='n', values_fill=0) %>%
        mutate(total=up+down) 

    # Write
    fwrite(count_dataframe, file=outfile, sep='\t')

}

#######################################################
#######################################################
########## S. 
#######################################################
#######################################################

#############################################
########## . 
#############################################