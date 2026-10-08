#################################################################
#################################################################
############### ARCHS4 census - Python Support ############
#################################################################
#################################################################
##### Author: Denis Torre
##### Affiliation: Huangfu Laboratory,
##### Memorial Sloan Kettering Cancer Center

#############################################
########## 1. Load libraries
#############################################
##### 1. Python modules #####
import os
import re
import json
import time
import gzip
import hashlib
import shutil
import subprocess
from datetime import datetime, timezone
import urllib.request
import urllib.parse
import xml.etree.ElementTree as ET
import h5py
import pandas as pd
import numpy as np
from sklearn.decomposition import PCA

##### 2. Custom modules #####
# Pipeline running

#############################################
########## 2. General Setup
#############################################
##### 1. Variables #####
# Sample metadata fields carried into the core table. ARCHS4's own field names
# are kept verbatim rather than renamed, so every column traces straight back to
# meta/samples with no translation layer to remember.
core_fields = [
	'geo_accession', 'series_id', 'title', 'source_name_ch1', 'characteristics_ch1',
	'organism_ch1', 'library_strategy', 'alignedreads', 'singlecellprobability',
	'instrument_model', 'platform_id', 'submission_date'
]

# extract_protocol_ch1 and data_processing are ~1.5 GB combined and no current
# filter reads them, so they go to a sidecar keyed by GSM. Routine reads of the
# core table stay cheap, while the fields stay available if the free-text recall
# question is ever revisited.
freetext_fields = ['extract_protocol_ch1', 'data_processing']

# Fields holding exactly one value across the whole human H5 (v2.7): every one of
# the 1,098,771 samples is Homo sapiens / RNA-Seq. These are asserted rather than
# filtered on -- filtering is a no-op today, but a future ARCHS4 release adding a
# second organism or library strategy would silently change what every downstream
# stage means.
constant_fields = {'organism_ch1': 'Homo sapiens', 'library_strategy': 'RNA-Seq'}

# Rows decoded per iteration. The metadata columns are byte strings totalling
# ~2 GB once decoded, so they are streamed in row blocks and appended to the
# output rather than materialised all at once.
chunk_size = 100000

# Smallest series worth carrying forward at all. classifyPerturbationSamples drops
# a series below this outright, rather than let it flow through counts extraction
# and PCA for no purpose -- matches min_comparison_samples, the real DESeq2 floor,
# rather than the looser threshold this used to be when that gate was deferred.
min_series_samples = 3

# Smallest arm a comparison may have, and smallest comparison the manifest will carry
# on. DESeq2 estimates the dispersion from the samples it is given, so one sample in an
# arm works when the other arm has replicates, at low power. A comparison of one sample
# per arm (two in all) cannot be fitted at all, so it is skipped and recorded in the
# skipped table instead of failing later inside the R job.
min_arm_samples = 1
min_comparison_samples = 3

# Below this ARCHS4-reported mapping rate (percent), or absent from ARCHS4
# altogether, a sample is treated as evidence the whole series needs re-running
# from FASTQ rather than trusted from the H5. See classifySeriesReprocessing.
min_archs4_pct_mapped = 30

#############################################
########## 3. Helper functions
#############################################

def decodeColumn(dataset, start, end):
	"""
	Read a row block of an ARCHS4 metadata column.

	Parameters:
	-----------
	dataset : h5py.Dataset
		A column under meta/samples or meta/genes
	start : int
		First row of the block
	end : int
		Last row of the block, exclusive

	Returns:
	--------
	Decoded strings for byte-string columns, or the raw array for numeric ones.
	"""
	block = dataset[start:end]

	# alignedreads and singlecellprobability are float64 and must stay numeric
	if block.dtype.kind == 'f':
		return block

	return [x.decode('utf-8', 'replace') if isinstance(x, bytes) else str(x) for x in block]

#######################################################
#######################################################
########## S1. ARCHS4 data
#######################################################
#######################################################

#############################################
########## 1. Sample metadata
#############################################

def extractSampleMetadata(infile, outfile):
	"""
	Extract the ARCHS4 sample metadata from the H5 as a core analysis table plus
	a free-text sidecar, so that no later stage needs to open the H5 for metadata.

	Parameters:
	-----------
	infile : str
		Path to the ARCHS4 human_gene H5 file
	outfile : str
		Path to the gzipped core metadata TSV; the sidecar path is derived from it
	"""
	# Library
	import gzip

	# Get sidecar outfile
	freetext_file = outfile.replace('.tsv.gz', '_freetext.tsv.gz')

	# Read
	f = h5py.File(infile, 'r')
	samples = f['meta/samples']
	nr_samples = samples['geo_accession'].shape[0]
	print(f'[extractSampleMetadata] {nr_samples:,} samples in {infile}')

	# Write to temporary paths first: run_job skips any task whose outfile already
	# exists, so a half-written or failed table left in place would be silently
	# treated as complete on the next run
	core_tempfile     = f'{outfile}.tmp'
	freetext_tempfile = f'{freetext_file}.tmp'

	accessions = set()
	violations = {}

	# Stream both tables in a single pass over the H5, one row block at a time
	with gzip.open(core_tempfile, 'wt') as core_handle, gzip.open(freetext_tempfile, 'wt') as freetext_handle:

		for start in range(0, nr_samples, chunk_size):

			end = min(start + chunk_size, nr_samples)

			# Build the core block, with sample_index recording the H5 column
			# position so a count slice can be taken without a lookup
			core_dataframe = pd.DataFrame({field: decodeColumn(samples[field], start, end) for field in core_fields})
			core_dataframe.insert(0, 'sample_index', np.arange(start, end))

			# Build the free-text block, keyed by GSM so it can be joined back on demand
			freetext_dataframe = pd.DataFrame({field: decodeColumn(samples[field], start, end) for field in freetext_fields})
			freetext_dataframe.insert(0, 'geo_accession', core_dataframe['geo_accession'])

			# Get any value of a single-valued field that is not the expected one
			for field, expected in constant_fields.items():
				unexpected = set(core_dataframe[field].unique()) - {expected}
				if unexpected:
					violations.setdefault(field, set()).update(unexpected)

			# Merge the block's accessions in, to check GSM uniqueness across blocks
			accessions.update(core_dataframe['geo_accession'])

			# Write
			core_dataframe.to_csv(core_handle, sep='\t', index=False, header=(start == 0))
			freetext_dataframe.to_csv(freetext_handle, sep='\t', index=False, header=(start == 0))

			print(f'[extractSampleMetadata] wrote {end:,}/{nr_samples:,} samples')

	# Check the single-valued fields, which this pipeline asserts rather than filters on
	if violations:
		raise ValueError(f'[extractSampleMetadata] unexpected values in single-valued fields: {violations}')

	# Check GSM uniqueness, since sample_index is only a safe key if GSMs are 1:1
	if len(accessions) != nr_samples:
		raise ValueError(f'[extractSampleMetadata] {nr_samples:,} rows but {len(accessions):,} distinct GSMs')

	# Export, renaming into place only once every check has passed
	os.rename(core_tempfile, outfile)
	os.rename(freetext_tempfile, freetext_file)
	print(f'[extractSampleMetadata] wrote {outfile} and {freetext_file}')

#############################################
########## 2. Gene annotations
#############################################

def extractGeneAnnotations(infile, outfile):
	"""
	Extract the ARCHS4 gene index as an annotation table, for annotating
	differential expression results and mapping GSEA gene sets.

	Parameters:
	-----------
	infile : str
		Path to the ARCHS4 human_gene H5 file
	outfile : str
		Path to the gene annotation TSV
	"""
	# Read
	f = h5py.File(infile, 'r')
	genes = f['meta/genes']
	nr_genes = genes['ensembl_gene'].shape[0]

	# Build, leaving row order exactly as the H5 has it so this table doubles as
	# the row index of any slice taken from data/expression
	result_dataframe = pd.DataFrame({
		'gene_id'      : decodeColumn(genes['ensembl_gene'], 0, nr_genes),
		'gene_name'    : decodeColumn(genes['symbol'], 0, nr_genes),
		'gene_biotype' : decodeColumn(genes['biotype'], 0, nr_genes)
	})

	# Check gene_id uniqueness, since it is the key every count matrix is built on
	if result_dataframe['gene_id'].duplicated().any():
		raise ValueError('[extractGeneAnnotations] gene_id is not unique')

	# Get the duplicated symbols, which share a gene_name across paralogous
	# Ensembl loci -- reported so no downstream join is ever keyed on gene_name
	nr_duplicated_symbols = int(result_dataframe['gene_name'].duplicated().sum())

	# Write
	result_dataframe.to_csv(f'{outfile}.tmp', sep='\t', index=False)

	# Export
	os.rename(f'{outfile}.tmp', outfile)
	print(f'[extractGeneAnnotations] {nr_genes:,} genes, {nr_duplicated_symbols:,} duplicated symbols, wrote {outfile}')

#############################################
########## 2b. Canonical gene map
#############################################
# The kallisto reference ARCHS4 quantified against carries transcripts on the
# GRCh38 alternate-haplotype (CHR_HSCHR*) and fix-patch (CHR_HG*) contigs, each
# copy under its own Ensembl gene_id, so kallisto's EM splits the reads of one
# locus across several rows -- e.g. POU5F1 is spread over the primary chr6
# copy plus six alt-MHC copies, and the primary row holds only ~55% of the
# locus' reads. The split depends on genotype and on edits to the locus
# itself, so it is collapsed back onto the primary gene_id before DESeq2.

PRIMARY_CONTIGS = set([str(x) for x in range(1, 23)] + ['X', 'Y', 'MT'])

def buildCanonicalGeneMap(infiles, outfile):
	"""
	Map every ARCHS4 gene_id to the gene_id its counts are summed onto. A gene
	on an alternate-haplotype or patch contig (CHR_*) maps to the one
	primary-assembly gene_id sharing its gene_name; every other gene maps to
	itself -- primary genes, unplaced KI/GL scaffold genes (not alternates of
	any primary locus), alt genes whose gene_name is only an Ensembl id
	placeholder, and alt genes whose gene_name has more than one primary
	match. Paralogs on the primary assembly are never merged.

	Parameters:
	-----------
	infiles : list
		The ARCHS4 gene annotation TSV and the kallisto reference cDNA and
		ncRNA FASTAs, whose headers carry each transcript's contig and gene
	outfile : str
		Path to the canonical gene map TSV
	"""
	# Split infiles
	gene_file        = [x for x in infiles if 'gene_annotations' in x][0]
	reference_fastas = [x for x in infiles if x.endswith('.fastq.gz')]

	# Read the contig of every gene from the reference FASTA headers, e.g.
	# ">ENST00000376243.8 cdna chromosome:GRCh38:CHR_HSCHR6_MHC_QBL_CTG1:... gene:ENSG00000206454.12 ..."
	header_pattern = re.compile(r'^>\S+\s\S+\s(?:chromosome|scaffold):[^:]+:([^:]+):.*gene:(\S+)')
	gene_to_contig = {}
	for fasta_file in reference_fastas:
		with gzip.open(fasta_file, 'rt') as f:
			for line in f:
				if not line.startswith('>'):
					continue
				match = header_pattern.match(line)
				if match:
					gene_to_contig[match.group(2).split('.')[0]] = match.group(1)

	# Read gene annotations, keeping their row order (the H5 row index)
	result_dataframe = pd.read_csv(gene_file, sep='\t', keep_default_na=False, na_values=[], usecols=['gene_id', 'gene_name'])
	result_dataframe['contig'] = result_dataframe['gene_id'].map(gene_to_contig)
	if result_dataframe['contig'].isna().any():
		missing = result_dataframe.loc[result_dataframe['contig'].isna(), 'gene_id'].tolist()
		raise ValueError(f'[buildCanonicalGeneMap] {len(missing):,} gene_ids not in the reference FASTAs, e.g. {missing[:5]}')

	# Get the symbols carried by exactly one primary-assembly gene_id
	is_primary = result_dataframe['contig'].isin(PRIMARY_CONTIGS)
	primary_dataframe = result_dataframe[is_primary & (result_dataframe['gene_name'] != '')]
	nr_primary_ids = primary_dataframe.groupby('gene_name')['gene_id'].transform('nunique')
	primary_lookup = dict(zip(primary_dataframe.loc[nr_primary_ids == 1, 'gene_name'], primary_dataframe.loc[nr_primary_ids == 1, 'gene_id']))

	# Build, remapping only alt-haplotype and patch genes with a real symbol
	is_alternate = result_dataframe['contig'].str.startswith('CHR_') & ~result_dataframe['gene_name'].str.startswith('ENSG') & (result_dataframe['gene_name'] != '')
	result_dataframe['canonical_gene_id'] = result_dataframe['gene_id']
	remapped = result_dataframe.loc[is_alternate, 'gene_name'].map(primary_lookup).dropna()
	result_dataframe.loc[remapped.index, 'canonical_gene_id'] = remapped

	# Check every canonical id is itself canonical, so one collapse pass suffices
	canonical_ids = set(result_dataframe.loc[result_dataframe['gene_id'] == result_dataframe['canonical_gene_id'], 'gene_id'])
	if not result_dataframe['canonical_gene_id'].isin(canonical_ids).all():
		raise ValueError('[buildCanonicalGeneMap] some canonical_gene_ids are themselves remapped')

	# Write
	result_dataframe.to_csv(f'{outfile}.tmp', sep='\t', index=False)

	# Export
	os.rename(f'{outfile}.tmp', outfile)
	pou5f1_ids = result_dataframe.loc[result_dataframe['gene_name'] == 'POU5F1', 'canonical_gene_id'].unique().tolist()
	print(f'[buildCanonicalGeneMap] {len(remapped):,}/{len(result_dataframe):,} genes collapsed onto {len(canonical_ids):,} canonical gene_ids '
		  f'(POU5F1 -> {pou5f1_ids}), wrote {outfile}')


def collapseAlternateLoci(count_dataframe, map_dataframe):
	"""
	Sum the counts of alternate-haplotype and patch gene_ids onto their
	canonical gene_id (buildCanonicalGeneMap), returning the matrix on the
	canonical gene axis in annotation row order.

	Parameters:
	-----------
	count_dataframe : pandas.DataFrame
		gene_id plus one count column per sample, on the full ARCHS4 gene axis
	map_dataframe : pandas.DataFrame
		The canonical gene map (gene_id, canonical_gene_id)

	Returns:
	--------
	pandas.DataFrame, gene_id plus the same sample columns, summed.
	"""
	sample_columns = [x for x in count_dataframe.columns if x != 'gene_id']
	if not (count_dataframe['gene_id'].values == map_dataframe['gene_id'].values).all():
		raise ValueError('[collapseAlternateLoci] count matrix gene_id axis does not match the canonical gene map')

	# Sum onto the canonical ids, then restore annotation row order
	canonical_order = map_dataframe.loc[map_dataframe['gene_id'] == map_dataframe['canonical_gene_id'], 'gene_id']
	summed_dataframe = count_dataframe[sample_columns].astype(np.uint64).groupby(map_dataframe['canonical_gene_id'].values).sum()
	result_dataframe = summed_dataframe.loc[canonical_order.values].astype(np.uint32)

	# Check no counts were gained or lost
	if not (result_dataframe.sum(axis=0).values == count_dataframe[sample_columns].astype(np.uint64).sum(axis=0).values).all():
		raise ValueError('[collapseAlternateLoci] column totals changed in the collapse')

	result_dataframe.insert(0, 'gene_id', canonical_order.values)
	return result_dataframe.reset_index(drop=True)

#######################################################

########## S1. ARCHS4 data (continued)
#######################################################
#######################################################

#############################################
########## 3. Pluripotent samples
#############################################
# Every regex below is transplanted verbatim from sandbox045's
# 06-filter_pluripotent_perturbation_samples.py with its v18 feature flags
# resolved to their enabled state, since v19 is defined as a pure port of v18.
# The explanatory comments come across with them: they record which GEO series
# each pattern was written against, which is the only reason the odd-looking
# boundary constructions are correct rather than arbitrary.

# Acronym and name collisions that are not pluripotent lines at all.
# t-hesc/t hesc/thesc (meant to veto the specific "T-hESC" cell line) removed
# entirely: unanchored to a word boundary, it matched as a bare substring of
# any word ending in "t" immediately before "hESC" text -- "WT hESCs",
# "mutant hESC", "triple-knockout hESC", etc. -- silently excluding 507
# samples across 28 series corpus-wide, 2 of them already in the review
# artifact (GSE150072-GSE169209, GSE189944). See the "we need to fix this"
# investigation this pattern's removal traces back to.
known_non_esc_pat = re.compile(
	r"(endometrial|crl-4003|"
	r"tissue: tumor|glioblastoma|"
	r"lymphoma|leukemia|\bhiv\b|cutaneous t cell|endoc-|"
	# Pluripotent-sounding lines that are not hPSCs: embryonal carcinoma (NTERA2/NT2D1,
	# TCam-2), "Muse"/"pluripotent-like" adult cells, and PSC = primary sclerosing
	# cholangitis. A bare "nt2" is deliberately not listed -- it names nuclear-transfer
	# ESC lines ("NT2") in GSE53094/GSE61390.
	r"embryonal carcinoma|ntera|nt2/?d1|tcam-?2|h(?:a)?ematopoietic pluripotent|"
	r"(?<![a-z0-9])muse(?![a-z0-9])|pluripotent-like|germ cell cancer|primary sclerosing)"
)

# A plate/well coordinate ("well: H1") can coincidentally contain a named hESC-line
# pattern, so this guards line_hit (a bare name match) against that collision. Kept
# separate from known_non_esc_pat so it can be scoped to line_hit only instead of
# also vetoing an explicit pluripotency match -- which excluded ~10,000 samples
# (GSE118723, GSE121265, GSE77288; explicit "cell type: LCL-derived iPSC") purely
# because their characteristics also carried an ordinary "well: A01" field.
line_collision_pat = re.compile(r"\bwell[:\s]|\bwell number\b|plate id|plate:")

# strain/cell/line/background keys added: GSE99687 names its line only as
# "strain: H9, cell: hES", so neither the line name nor "hES" was ever read.
line_key_pat = re.compile(
	r"\b(?:cell[ _]?line|es[ _]?line|esc[ _]?line|hesc[ _]?line|stem cell line|"
	r"cell type|cell line/type|cell line background|genetic background|source line|"
	r"parental (?:cell )?line|strain|line|cell)\s*:\s*([^,|]+)"
)

# Short pluripotency acronyms ("hES", "hiPS", "iPS", "PSC"), trusted inside
# line_context only: as free text, "PSC" is also primary sclerosing cholangitis or
# primary somatosensory cortex. A bare "es" is deliberately not listed -- it hits the
# ES-2 ovarian and MHH-ES-1/RD-ES Ewing lines.
line_acronym_pat = re.compile(r"(?<![a-z0-9])(?:h?ipss?|h?pscs?|hes|hes cells?|human es cells?)(?![a-z0-9])")

# Pluripotency wording: hESC/embryonic-stem-cell OR iPSC/induced-pluripotent/hPSC
# generic terms. Uses (?<![a-z0-9])X(?![a-z0-9]) instead of \b so a trailing plural
# "s" still matches ("iPSCs", "hESCs" -- extremely common phrasing that \b...\b
# silently missed) and so an underscore-glued token ("...KO_iPSC") doesn't defeat
# the match either (\b treats "_" as a word character; this lookaround doesn't).
#
# escs?/es cells?/ips cells? added: the original list only recognised the
# h-prefixed forms (hesc/hipsc/hpsc) or the fully spelled-out phrases, missing
# every sample that dropped the "h" or wrote "iPS cell(s)"/"ES cell(s)" as two
# words instead of the fused acronym. Verified corpus-wide: bare "ESC"/"ESCs"
# alone missed 2,402 samples, spelled-out "ES cell(s)" missed 299, and
# "iPS cell(s)" missed 814 -- none of them caught by anything else in this
# pattern. The bare "escs?" alternative cannot also fire inside "hescs" (the
# leading lookbehind blocks a match starting on the "e"), so this does not
# double-count or destabilise the existing h-prefixed matches.
pluripotent_pat = re.compile(
	r"(?<![a-z0-9])(?:hescs?|h\.esc|human embryonic stem|embryonic stem cells?|escs?|es cells?|"
	r"hipscs?|h\.ipsc|human induced pluripotent|induced pluripotent stem cells?|ips cells?|"
	r"human pluripotent stem cells?|hpscs?|ipscs?|"
	# The bare "pluripotent stem cell(s)" / "pluripotent cell line" form, with no
	# "human"/"induced" in front of it
	r"pluripotent (?:stem )?cells?(?: lines?)?)(?![a-z0-9])"
)

# A hit here admits the sample on the line name ALONE, so only names that are
# unambiguously a human pluripotent line belong in this list. The second row covers
# lines that carry the modern field but were absent from the original hESC-era list,
# so a series naming only e.g. "WTC11" and never writing "iPSC" was dropped outright.
# Deliberately NOT added: bare "GM" Coriell IDs and "IMR90" (both name
# fibroblast/lymphoblastoid parents as often as the iPSC derived from them) and
# "MEL1" (collides with melanoma lines). shef[0-9] (not shef[0-9]*) requires >=1
# trailing digit -- real Sheffield lines are always numbered (SHEF1, SHEF3, ...),
# and a bare "shef" with no digit is what let the "A673/TR/shEF" plasmid name
# (shRNA against EWS-FLI1, an Ewing-sarcoma construct with no relation to hESC
# lines) collide with this pattern.
_line_core = r"h1|h7|h9|h13|h14|hues[0-9]*|wa0[0-9]|wa09|shef[0-9]|es0[0-9]|bg0[0-9]|pgp1"
_line_modern = r"wtc-?11|kolf2|rues[0-9]*|ncrm-?[0-9]+|hpsi[0-9a-z]*|201b7|253g1|409b2|1383d6"
# hPSCreg codes ("WAe009-A", the registry name for H9, GSE318259), Whitehead WIBR
# lines, and other named lines. MEL1/2 is guarded against the SK-MEL melanoma lines.
_line_registry = r"kolf-2|wibr-?[0-9]+|esi-?0[0-9]{2}|ucsf-?4|(?<!sk-)(?<!sk)mel-?[12]|hes-?[2-9]|[a-z]{2,6}[ei][0-9]{3}-[a-z]"
line_pat = re.compile(r"\b(?:" + _line_core + r"|" + _line_modern + r"|" + _line_registry + r")\b")

# Differentiation / derived-progeny exclusion. "derived" is scoped so it only fires
# for "hESC/iPSC-derived <progeny>" (abbreviated OR spelled-out) or "derived from <a
# named pluripotent line>", never "iPSC/hESC derived FROM fibroblasts/PBMCs/blood"
# (reprogramming origin -- still pluripotent).
_diff_progeny_derived = (
	r"(?:hesc|hipsc|ipsc|esc|psc)s?[- ]derived|"
	# A bare "ES-derived" was not covered by the alternation above, which starts at
	# "esc" -- so GSE57395's 35 perturbation samples ("cell type: ES-derived cells",
	# 5-7 days into a hematoendothelial protocol) passed the veto while their own
	# controls stayed "cell type: Embryonic stem cells". Guarded by a lookbehind so
	# it cannot fire inside an ordinary plural ("cell lines-derived").
	r"(?<![a-z0-9])es[- ]derived|"
	r"stem cells?[ -]derived|stem cell line[ -]derived|"
	r"derived from (?:hesc|hipsc|ipsc|h1|h7|h9|h13|h14|hues[0-9]*|wa0[0-9]|"
	r"shef[0-9]*|es0[0-9]|bg0[0-9])\b"
)

# The original progeny list grew from whatever was encountered at the time and was
# heavily weighted toward neural, cardiac and germ-layer wording -- it had no
# mesenchymal, haematopoietic, skin, renal or pancreatic terms at all, which is how
# "H9 osteoblasts, shCORIN" reached the manifest. These fill that gap.
#
# Two deliberate omissions. "fibroblast" is NOT vetoed: it is the commonest
# REPROGRAMMING ORIGIN ("iPSC derived from fibroblasts"), so vetoing it would
# discard bona fide iPSC lines -- the same trap the derived-progeny scoping above
# exists to avoid. Bare "epithelial" is NOT vetoed either: primed hPSCs are
# routinely described as having epithelial morphology.
_somatic_lineage_terms = (
	r"|osteoblast|osteocyte|osteoclast|osteogenic|adipocyte|adipogenic|adipose|"
	r"keratinocyte|melanocyte|"
	r"astrocyte|oligodendrocyte|microglia|"
	r"h(?:a)?ematopoiet|erythroid|erythrocyte|megakaryocyte|monocyte|granulocyte|"
	r"neutrophil|lymphocyte|"
	r"myoblast|myotube|smooth muscle|"
	r"pancrea|islet|"
	r"podocyte|nephron|\brenal\b|\bkidney\b|"
	r"alveolar|airway|\blung\b|"
	r"enterocyte|intestinal|colonic|thymic"
)

# Boundary-style terms use (?<![a-z0-9])X(?![a-z0-9]) so a bare abbreviation doesn't
# match inside an unrelated longer word -- but that same right-hand boundary blocks
# the common plural ("NPCs", "NSCs", ...), so every one of these needs an explicit
# "s?" inside the boundary, not after it.
diff_pat = re.compile(
	_diff_progeny_derived + r"|" +
	# "differentiat" is a substring of "UNdifferentiated" -- the single most common
	# way to label the pluripotent baseline -- so the bare term was vetoing exactly
	# the samples this pipeline is built to collect. The negative lookbehinds keep
	# "differentiated/differentiation" vetoing while letting "undifferentiated" /
	# "un-differentiated" / "non-differentiated" through. A sample naming BOTH states
	# ("undifferentiated hESC and differentiated derivatives") still matches on the
	# bare word and is excluded, which is the conservative outcome.
	r"(?<!un)(?<!un-)(?<!non)(?<!non-)differentiat"
	# "ihNPC" (induced human neural progenitor cell, GSE179882's source_name) has a
	# letter before "hnpc", so the lookbehind on the h?npc form never let it match.
	r"|organoid|(?<![a-z0-9])i?h?npcs?(?![a-z0-9])|"
	r"neural progenitor|progenitor|"
	r"neuron|cardiomyocyte|hepatocyte|endocrine|"
	r"(?<![a-z0-9])day\s*[1-9]\d*|(?<![a-z0-9])d[1-9]\d{0,2}(?![a-z0-9])"
	# A day-code glued directly onto a preceding date/clone digit string with no
	# separator ("MLO_DJ0307d60", day 60) has no non-alphanumeric character before
	# "d", so the boundary-guarded alternative above never sees it. Requiring 2-4
	# digits immediately before "d" targets that date/clone-code shape specifically,
	# so it doesn't start matching inside ordinary gene symbols like CD34/CD63.
	r"|\d{2,4}d[1-9]\d{0,2}(?![a-z0-9])"
	r"|bilaminoid|retinal|epicardium|ventricular|cerebral|(?<![a-z0-9])h?nscs?(?![a-z0-9])|"
	r"neural stem cells?|neural crest|"
	r"embryoid|gastrulat|mesendoderm|endoderm|ectoderm|mesoderm|primitive streak|"
	r"teratoma|(?<![a-z0-9])bmp4(?![a-z0-9])|activin|(?<![a-z0-9])chir(?![a-z0-9])|"
	r"wnt3a|retinoic acid|(?<![a-z0-9])ra(?![a-z0-9])|"
	r"dorsomorphin|sb431542|forskolin|"
	r"trophoblast|cytotrophoblast|syncytiotrophoblast|(?<![a-z0-9])evts?(?![a-z0-9])|"
	r"(?<![a-z0-9])pgclcs?(?![a-z0-9])|primordial germ cell|"
	r"(?<![a-z0-9])epilcs?(?![a-z0-9])|epiblast[- ]like|"
	r"neural induction|induction medium|hepatic|amniotic|"
	r"chondrocyte|chondrogenic|endothelial|skeletal muscle|myogenic|"
	r"\batra\b|tgfb(?!r)|tgf-beta|tgf\xee\xb2|"
	# The plural "hESCs-CM" (GSE186518's "cell type: hESCs-CM", a MYH6:mCherry
	# cardiomyocyte line) did not match the singular-only form below, and "hESCs" as
	# a substring of it satisfied the pluripotency admission at the same time.
	r"(?:ipsc|hipsc|hesc|esc)s?-cms?\b|macrophage|(?<![a-z0-9])imacs?(?![a-z0-9])|"
	r"(?<![a-z0-9])h?mscs?(?![a-z0-9])|mesenchymal stem cell|"
	r"hemogenic endothelium|"
	r"(?<![a-z0-9])t-cells?\b|(?<![a-z0-9])t cells?(?![a-z0-9])|cd4\+cd8\+"
	+ _somatic_lineage_terms
	# "presomite" (paraxial-mesoderm reporter stage) and "MLO" (midbrain-[like-]
	# organoid) both passed through uncaught: neither term nor "organoid" itself
	# appeared in text that instead just carried the parental line's tissue label.
	+ r"|presomit(?:e|ic)?|somitic|(?<![a-z0-9])somites?(?![a-z0-9])|"
	  r"midbrain organoid|(?<![a-z0-9])mlo(?![a-z0-9])"
	# "endoderm" alone doesn't catch a gut-tube regional label like "cell type:
	# Foregut" -- differentiated gut-tube tissue with no literal "endoderm" or
	# "differentiat" wording anywhere in its metadata.
	+ r"|foregut|midgut|hindgut|gut tube"
	# GSE146225 abbreviates the differentiation state as a bare "ENDO" (vs "UD" for
	# undifferentiated) rather than spelling out "endoderm", so half of its TP53_KO
	# perturbation arm was genuinely differentiated endoderm and slipped past the
	# "endoderm" term above. Verified corpus-wide: affects exactly 30 samples, all
	# from this one series.
	+ r"|(?<![a-z0-9])endo(?![a-z0-9])"
	# A staged differentiation protocol records its stage in a dedicated field
	# ("Stage: S5") while leaving cell type stamped as the parental line on every
	# sample, so no wording anywhere in the record describes the actual cell state.
	# GSE225389 is entirely S5-S7 (pancreatic endocrine precursor to maturing beta
	# cell) and GSE205163 spans S0-S4; both passed the veto with every sample marked
	# "cell type: human embryonic stem cells (hESC)". S0 is the pluripotent stage and
	# is deliberately not matched, so a staged series keeps its undifferentiated arm.
	+ r"|stage:\s*s[1-9]"
	# The same protocols abbreviate the stage as a two-letter cell-type code rather
	# than spelling it out -- DE (definitive endoderm), PE (pancreatic endoderm), PP
	# (pancreatic progenitor), PFG (posterior foregut). Same failure as the bare
	# "ENDO" abbreviation above. Anchored to the cell-type key, since these codes are
	# far too short to match as free text.
	+ r"|cell type:\s*(?:de|pe|pp|pfg)(?![a-z0-9])"
	# GSE275368 carries the stage only as a title token ("ONECUT1hom_PP_rep1"), with
	# source_name naming the parental line ("hESC HUES8") and no cell-type field at
	# all. Only "_PP_" is matched: "_DE_" was tested and reverted because a protocol
	# name carries the target stage even on its undifferentiated baseline
	# (GSE127199's "Day0_Rep1", source_name "Day0_DE_diff", is the day-0 starting
	# point of a DE differentiation, not DE). Every series needing the DE/PE codes
	# states them in a cell-type field, which the term above already reads.
	+ r"|_pp_"
	# A multi-week differentiation timecourse recorded as "age: 15d". The existing
	# day-code terms both miss this shape: the boundary-guarded one needs a
	# non-alphanumeric before "d" (here a digit precedes it), and the fused one needs
	# digits after "d" (here an underscore follows). GSE172199 is 15d/20d/30d/60d
	# neural differentiation with no day-0 sample anywhere in the series. Scoped to
	# "age:" alone -- "time point:" was tested and reverted, since it records
	# treatment duration rather than differentiation age ("time point: 3d" on
	# GSE155563's undifferentiated siNT/siNFATC3 samples).
	+ r"|age:\s*\d{1,3}\s*d(?![a-z0-9])"
	# The abbreviated derived forms ("iPS-derived", "hES-derived DE" in GSE129412,
	# "hiPS-CMs") and wording the list above missed: GSE271456/GSE271457 "iPS-derived
	# vascular endothelium", GSE202364 "MSC derivated from hIPSc". "cardiac myocytes"
	# keeps out GSE217421/GSE217423, whose only veto was a well coordinate.
	+ r"|(?<![a-z0-9])h?ips[- ]derived|(?<![a-z0-9])hes[- ]derived|(?<![a-z0-9])h?ips-?(?:cms?|ecs?|mgls?)(?![a-z0-9])"
	+ r"|derivated|rosette|melanoblast|endothelium|cardiac myocytes?"
)

# Tokens that look like day codes but are not: Illumina index barcodes
# ("IndexD701-D505", all of GSE144043), plate/well coordinates ("well: D10",
# GSE121265/GSE77288), and line names (1383D6, 317D6, D551). Removed from the text
# before diff_pat is matched, so only the day-code veto stops seeing them.
day_code_scrub_pat = re.compile(
	r"index[a-z]?[0-9]{3}-d[0-9]{3}|(?<![a-z0-9])d7[0-9]{2}-d5[0-9]{2}"
	r"|\b(?:well|plate|position)\s*:\s*[a-z0-9_-]+"
	r"|\b(?:1383d[0-9]+|317d6|d551)\b"
)

# Assay types that are not bulk poly-A RNA-seq and cannot share a DESeq2 model with
# it. Kept separate from diff_pat because this is a library-type judgement, not a
# statement about the cell's differentiation state -- these samples are usually
# perfectly good pluripotent cells, just measured a way that is not comparable.
#
# ARCHS4 gives no help here: meta/samples stamps library_strategy as "RNA-Seq" for
# every one of the 1,098,771 samples (the constant_fields assertion in
# extractSampleMetadata confirms it), so the only evidence is free text.
#
# What each term is for:
#   - single cell: GSE81673 put 201 individual cells into one comparison as if they
#     were biological replicates (83 vs 118), which inflates significance by orders
#     of magnitude -- the true experimental unit is 2 plate captures per arm. The
#     same series' biology is already covered correctly in bulk by GSE76626.
#     GSE217542 and GSE241441 are scRNA-seq re-runs of clones already present as
#     bulk comparisons, so dropping them also removes a double-count.
#   - ribosome profiling: reads cover CDS footprints only, so gene-level counts are
#     not on the same scale as RNA-seq (GSE199387 merged 3 RNA + 3 RP per arm).
#   - small RNA: near-disjoint gene coverage from mRNA (GSE56152's arms are one
#     mRNA plus one sRNA library of the same sample, so true n is 1).
#   - subcellular fraction: nuclear and cytoplasmic transcriptomes differ far more
#     than most perturbations (intron retention, lncRNA content). GSE245777 is worse
#     than merely merged -- its fractions are unbalanced across arms (2/1/2 vs
#     2/2/2), so fraction is confounded with genotype.
#
# Deliberately narrow. "single cell" is required to sit next to an assay word rather
# than matched bare, since dissociation protocols routinely say "single cell
# suspension" in an ordinary bulk experiment; likewise "small rna" is anchored to a
# library/source context for the same reason.
nonbulk_pat = re.compile(
	r"single[- ]cell (?:transcriptome|rna|mrna|library|libraries|sequencing)|"
	# Lookaround rather than \b, for the same reason pluripotent_pat uses it: \b
	# counts "_" as a word character, so "\bscrna" never matched the extremely common
	# underscore-glued form ("CDKO1102_hESC_scRNAseq", GSE217542 -- an scRNA-seq
	# re-run of clones already present as a bulk comparison).
	r"(?<![a-z0-9])s[cn]rna-?seq|10x genomics|"
	r"library strategy:\s*scrna|"
	r"ribosome protect|ribo-?seq|ribosome profiling|"
	r"small rna-?seq|small rna librar|(?<![a-z0-9])srna(?![a-z0-9])|"
	r"fraction:\s*(?:nuc|cyto)"
)

# Column order of the output, matching sandbox045's v18 file exactly so parity is a
# straight file comparison. ARCHS4's _ch1 suffixes are dropped here because that is
# how v18 named them.
pluripotent_columns = [
	'organism', 'title', 'source_name', 'characteristics', 'series_id',
	'library_strategy', 'geo_accession', 'sample_index', 'line_context'
]

# Every free-text field in pluripotent_columns, pinned to str on read. Without
# this, a series whose source_name (or title/characteristics) happens to be
# purely numeric for every one of its samples -- e.g. GSE271585's lab codes
# ("7204", "8059", ...) -- gets its whole column silently re-inferred as
# float64 on the next stage's read, which then crashes building the
# classification text blob ("can only concatenate str (not 'float') to str").
text_dtype = {'title': str, 'source_name': str, 'characteristics': str, 'organism': str, 'line_context': str}


def extractLineContext(characteristics):
	"""
	Pull out the values of cell-line/cell-type keys from a characteristics string,
	so a bare well or plate ID elsewhere in the record cannot pose as a line name.

	Parameters:
	-----------
	characteristics : str
		The raw characteristics_ch1 value

	Returns:
	--------
	The concatenated key values, lowercased by the caller.
	"""
	return ' '.join(m.strip() for m in line_key_pat.findall(characteristics.lower()))


def applyPluripotentFilter(metadata_dataframe, log_prefix='applyPluripotentFilter', included_gsms=()):
	"""
	Apply the pluripotent (hESC or iPSC), non-differentiated, bulk-assay filter
	to a sample metadata table. Shared by filterPluripotentSamples, which runs it
	over the whole ARCHS4 metadata table, and addMissingGeoSamples, which runs
	the identical filter over a series' GEO-only gap samples so a sample is
	added back only if it would have qualified in the first place.

	Parameters:
	-----------
	metadata_dataframe : pd.DataFrame
		Sample metadata with ARCHS4's own column names (sample_index,
		geo_accession, series_id, title, source_name_ch1, characteristics_ch1,
		organism_ch1, library_strategy)
	log_prefix : str
		Tag used on the summary print lines
	included_gsms : collection of str
		GSMs admitted by hand regardless of every check below (the manual
		sample inclusion list, see filterPluripotentSamples)

	Returns:
	--------
	The filtered sample dataframe, columns matching pluripotent_columns
	"""
	# ARCHS4's _ch1 field names are dropped to match how v18 named these columns
	metadata_dataframe = metadata_dataframe.rename(columns={
		'organism_ch1': 'organism', 'source_name_ch1': 'source_name', 'characteristics_ch1': 'characteristics'
	})

	# Build the matching fields: line_context restricts line-name evidence to
	# cell-line/cell-type keys, while blob is the free-text catch-all
	metadata_dataframe['line_context'] = (
		metadata_dataframe['characteristics'].apply(extractLineContext) + ' ' + metadata_dataframe['source_name']
	).str.lower()
	blob = (
		metadata_dataframe['title'] + ' | ' + metadata_dataframe['source_name'] + ' | ' + metadata_dataframe['characteristics']
	).str.lower()

	# Get the admission and veto hits
	pluripotent_hit = (
		blob.str.contains(pluripotent_pat, regex=True, na=False)
		| metadata_dataframe['line_context'].str.contains(line_acronym_pat, regex=True, na=False)
	)
	line_hit        = metadata_dataframe['line_context'].str.contains(line_pat, regex=True, na=False)
	known_non_esc   = blob.str.contains(known_non_esc_pat, regex=True, na=False)
	line_collision  = blob.str.contains(line_collision_pat, regex=True, na=False)

	# The well/plate trap vetoes a bare line-name match only, never explicit
	# pluripotency wording
	candidate = (pluripotent_hit & ~known_non_esc) | (line_hit & ~known_non_esc & ~line_collision)

	# Filter out differentiated and derived-progeny samples, after removing the
	# index/well/line-name tokens that only look like day codes
	diff_hit = blob.str.replace(day_code_scrub_pat, ' ', regex=True).str.contains(diff_pat, regex=True, na=False)

	# Filter out assay types that cannot share a DESeq2 model with bulk RNA-seq.
	# ARCHS4's own metadata is always library_strategy=='RNA-Seq' already, so this
	# check is a no-op there; it only bites for GEO-sourced gap samples, which can
	# be any assay type (e.g. a ChIP-seq sibling cross-listed in the same series)
	nonbulk_hit = blob.str.contains(nonbulk_pat, regex=True, na=False) | (metadata_dataframe['library_strategy'] != 'RNA-Seq')

	# Filter out non-human samples. Neither pluripotent_pat nor line_pat requires
	# the word "human" ("mouse embryonic stem cells" matches "embryonic stem
	# cells" just as well), which never mattered while every candidate came from
	# ARCHS4's own human-only h5. It matters once candidates come straight from
	# GEO instead, which is not species-restricted.
	nonhuman_hit = metadata_dataframe['organism'] != 'Homo sapiens'

	# Add back the hand-admitted samples
	manual_hit = metadata_dataframe['geo_accession'].isin(set(included_gsms))

	result_dataframe = metadata_dataframe.loc[(candidate & ~diff_hit & ~nonbulk_hit & ~nonhuman_hit) | manual_hit, pluripotent_columns]

	print(f'[{log_prefix}] Samples: {len(metadata_dataframe):,}')
	print(f'[{log_prefix}] Pluripotent (hESC/iPSC) candidates: {candidate.sum():,}')
	print(f'[{log_prefix}] Excluded as differentiated/derived-progeny: {(candidate & diff_hit).sum():,}')
	print(f'[{log_prefix}] Excluded as non-bulk library type or assay: {(candidate & ~diff_hit & nonbulk_hit).sum():,}')
	print(f'[{log_prefix}] Excluded as non-human: {(candidate & ~diff_hit & ~nonbulk_hit & nonhuman_hit).sum():,}')
	print(f'[{log_prefix}] Admitted from the manual inclusion list: {manual_hit.sum():,} of {len(set(included_gsms)):,}')
	print(f'[{log_prefix}] Pluripotent, non-differentiated samples kept: {len(result_dataframe):,}')
	if len(result_dataframe):
		print(f'[{log_prefix}] Distinct series: {result_dataframe["series_id"].nunique():,}')

	return result_dataframe


def filterPluripotentSamples(infiles, outfile):
	"""
	Filter the ARCHS4 sample metadata to pluripotent (hESC or iPSC),
	non-differentiated samples, then subdivide the result into one sample TSV
	per GEO series, written alongside outfile. Perturbation classification is
	deliberately not done here -- it belongs to the next stage.

	Parameters:
	-----------
	infiles : list
		The gzipped core sample metadata TSV, and the manual sample inclusion
		TSV (geo_accession, series_id, reason)
	outfile : str
		Path to the series manifest TSV; job_scheduler's own skip-if-exists
		check runs against this single sentinel file, since the per-series
		outputs below are a ruffus @subdivide glob rather than one fixed path

	Returns:
	--------
	None. Writes one archs4-<series_name>.tsv per series plus the manifest.
	"""
	# Read, keeping empty fields as empty strings rather than NaN so the regex
	# matching sees exactly what a direct read of the H5 would have produced
	metadata_file, inclusion_file = infiles
	metadata_dataframe = pd.read_csv(
		metadata_file, sep='\t', keep_default_na=False, na_values=[],
		usecols=['sample_index', 'geo_accession', 'series_id', 'title',
				 'source_name_ch1', 'characteristics_ch1', 'organism_ch1', 'library_strategy'],
		dtype={'geo_accession': str, 'series_id': str, 'title': str, 'source_name_ch1': str,
			   'characteristics_ch1': str, 'organism_ch1': str, 'library_strategy': str}
	)

	# Get the hand-admitted samples
	included_gsms = pd.read_csv(inclusion_file, sep='\t', comment='#')['geo_accession'].tolist()

	# Filter
	result_dataframe = applyPluripotentFilter(metadata_dataframe, log_prefix='filterPluripotentSamples', included_gsms=included_gsms)

	# Build one file per series, in the same directory the manifest itself lives in
	outdir = os.path.dirname(outfile)
	manifest_rows = []
	for series_id, series_dataframe in result_dataframe.groupby('series_id'):
		series_outfile = os.path.join(outdir, f'archs4-{sanitiseName(series_id)}-pluripotent_samples.tsv')
		series_dataframe.to_csv(f'{series_outfile}.tmp', sep='\t', index=False)
		os.rename(f'{series_outfile}.tmp', series_outfile)
		manifest_rows.append({'series_id': series_id, 'nr_samples': len(series_dataframe), 'samples_file': series_outfile})

	manifest_dataframe = pd.DataFrame(manifest_rows, columns=['series_id', 'nr_samples', 'samples_file']).sort_values('series_id')
	print(f'[filterPluripotentSamples] wrote {len(manifest_dataframe):,} series files')

	# Write
	manifest_dataframe.to_csv(f'{outfile}.tmp', sep='\t', index=False)

	# Export
	os.rename(f'{outfile}.tmp', outfile)
	print(f'[filterPluripotentSamples] wrote {outfile}')


#############################################
########## 4. Missing samples
#############################################
# ARCHS4's H5 has gaps it never reports in its own metadata: a GSM GEO confirms
# as belonging to an already-processed series, that ARCHS4 simply never indexed
# (e.g. GSE108115's five WT control samples). This queries GEO directly, per
# series, for the ground truth and adds the gaps back so they surface for
# manual review rather than silently vanishing.

GEO_SLEEP_SECONDS = 0.4
SRA_ESEARCH_URL   = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi'
SRA_ESUMMARY_URL  = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi'

# FASTQ reprocessing arm: kallisto 0.46.1 and its Ensembl release 107 index,
# matched to the exact version/build ARCHS4 itself used (validated against the
# H5's own values in sandbox049-archs4_sample_rescue, Pearson r ~1.0 on
# held-out samples). These are not this repo's own data -- reused in place
# from that sandbox rather than duplicating a 3.4GB index, and passed in as
# infiles from xalign_data_dir in pipeline-archs4-census.py. Called directly by
# subprocess rather than through archs4py/xalign's own wrapper, which hardcodes
# its kallisto output to one fixed shared directory (get_data_path()+
# "outkallisto") -- fine for that sandbox's one-sample-at-a-time script, but
# unsafe once many per-sample SLURM jobs run this concurrently.
KALLISTO_THREADS = 8


def geoFtpBucket(accession):
	"""
	Get the FTP directory bucket GEO files a series accession under (its last 3
	digits collapsed to 'nnn', e.g. GSE108115 -> GSE108nnn).

	Parameters:
	-----------
	accession : str
		A single GSE accession

	Returns:
	--------
	The bucket name
	"""
	prefix, digits = re.match(r'^([A-Z]+)(\d+)$', accession).groups()
	return f'{prefix}nnn' if len(digits) <= 3 else f'{prefix}{digits[:-3]}nnn'


def fetchSeriesFamilySoft(accession):
	"""
	Download and parse a GEO series' family SOFT file, returning every member
	sample's own metadata in the same field shape ARCHS4's metadata table uses.
	One request per series carries the full characteristics_ch1 and
	library_strategy fields applyPluripotentFilter needs, which GEO's own
	esummary does not.

	Parameters:
	-----------
	accession : str
		A single GSE accession

	Returns:
	--------
	Dict mapping GSM accession to a dict with title/source_name_ch1/
	characteristics_ch1/organism_ch1/library_strategy
	"""
	# A handful of legacy microarray-era series embed full per-sample data
	# tables directly in the SOFT format (GSE63058: 139 samples, 3.6GB
	# uncompressed) even though only a few metadata lines per sample are ever
	# read here. Reading the whole file into memory, decompressing it, decoding
	# it and splitting it into lines each make a full-sized copy, which OOM'd a
	# job with several GB of headroom -- the fix is to stream line by line
	# straight off the gzip wrapper rather than materialise any of those copies.
	url = f'https://ftp.ncbi.nlm.nih.gov/geo/series/{geoFtpBucket(accession)}/{accession}/soft/{accession}_family.soft.gz'
	last_error = None
	for attempt in range(1, 6):
		try:
			result = {}
			gsm, meta, characteristics = None, None, []
			with urllib.request.urlopen(url, timeout=120) as response:
				with gzip.GzipFile(fileobj=response) as gz:
					for raw_line in gz:
						line = raw_line.decode('utf-8', errors='replace').rstrip('\n')
						if line.startswith('^SAMPLE = '):
							if gsm is not None:
								meta['characteristics_ch1'] = ','.join(characteristics)
								result[gsm] = meta
							gsm, meta, characteristics = line[len('^SAMPLE = '):].strip(), {
								'title': '', 'source_name_ch1': '', 'organism_ch1': '', 'library_strategy': ''
							}, []
						elif line.startswith('^') and gsm is not None:
							meta['characteristics_ch1'] = ','.join(characteristics)
							result[gsm] = meta
							gsm = None
						elif gsm is not None and line.startswith('!Sample_'):
							key, _, value = line[len('!Sample_'):].partition(' = ')
							if key in meta:
								meta[key] = value
							elif key == 'characteristics_ch1':
								characteristics.append(value)
			if gsm is not None:
				meta['characteristics_ch1'] = ','.join(characteristics)
				result[gsm] = meta
			return result
		except Exception as e:
			last_error = e
			time.sleep(2 * attempt)
	raise RuntimeError(f'[fetchSeriesFamilySoft] {url} did not download after 5 attempts ({last_error})')


def sraPostXml(url, params):
	"""
	POST to an NCBI E-utilities endpoint and parse the response as XML, retrying
	with backoff on a transient bad response -- eutils' shared rate limit (3
	req/sec, not per-job) means a 429 is routine once several of these per-series
	jobs run concurrently, not an exceptional failure.

	Parameters:
	-----------
	url : str
		The E-utilities endpoint
	params : dict
		Form parameters for the POST body

	Returns:
	--------
	The parsed XML root element
	"""
	data = urllib.parse.urlencode(params).encode()
	last_error = None
	for attempt in range(1, 6):
		try:
			with urllib.request.urlopen(url, data=data, timeout=60) as response:
				return ET.fromstring(response.read())
		except Exception as e:
			last_error = e
			time.sleep(5 * attempt)
	raise RuntimeError(f'[sraPostXml] {url} did not return valid XML after 5 attempts ({last_error})')


def fetchSraTotalReads(gsm_list):
	"""
	Get each GSM's total sequenced reads (summed across every SRR run under it)
	from NCBI's SRA database -- the same source data/archs4-census/s01-archs.dir's
	fetch_read_metrics (R) reads for the full annotated table, scoped here to a
	handful of newly-added GSMs rather than the whole table.

	Parameters:
	-----------
	gsm_list : list
		GSM accessions to resolve

	Returns:
	--------
	Dict mapping GSM accession to its total read count (int). A GSM absent from
	the dict could not be resolved.
	"""
	if not gsm_list:
		return {}

	# Get the SRA UIDs for these GSMs
	term = ' OR '.join(gsm_list)
	root = sraPostXml(SRA_ESEARCH_URL, {'db': 'sra', 'term': term, 'retmax': len(gsm_list) * 3})
	uids = [id_el.text for id_el in root.findall('.//Id')]
	if not uids:
		return {}
	time.sleep(GEO_SLEEP_SECONDS)

	# Each DocSum nests its own embedded XML document as text, once for the
	# experiment (title, which names the GSM) and once for its runs (each run's
	# own total_spots)
	root = sraPostXml(SRA_ESUMMARY_URL, {'db': 'sra', 'id': ','.join(uids)})

	result = {}
	for doc_sum in root.findall('.//DocSum'):
		exp_xml_el  = doc_sum.find(".//Item[@Name='ExpXml']")
		runs_xml_el = doc_sum.find(".//Item[@Name='Runs']")
		if exp_xml_el is None or not exp_xml_el.text:
			continue
		title_el = ET.fromstring(f'<root>{exp_xml_el.text}</root>').find('.//Title')
		title = title_el.text if title_el is not None else ''
		gsm = title.split(':')[0].strip() if title.startswith('GSM') else None
		if gsm is None or gsm not in gsm_list:
			continue
		total_reads = 0
		if runs_xml_el is not None and runs_xml_el.text:
			for run_el in ET.fromstring(f'<root>{runs_xml_el.text}</root>').findall('.//Run'):
				total_reads += int(run_el.get('total_spots', 0))
		result[gsm] = total_reads
	return result


def fetchSraRunAccessions(gsm_list):
	"""
	Resolve each GSM to its SRA run accession(s) (SRR), sequencing layout, and
	instrument model -- the per-GSM detail the FASTQ reprocessing arm needs
	before it can download anything, going through the same eutils calls
	fetchSraTotalReads already makes for ncbi_total_reads, scoped here to one
	series' worth of GSMs rather than a handful of newly-added ones. A GSM can
	have more than one run (technical replicates/lanes ARCHS4's own pipeline
	concatenates before quantifying), hence a list rather than a single SRR.

	Parameters:
	-----------
	gsm_list : list
		GSM accessions to resolve

	Returns:
	--------
	Dict mapping GSM accession to {'srrs': [...], 'library_layout': str,
	'instrument_model': str}. A GSM absent from the dict has no matching SRA
	experiment at all; one present with an empty 'srrs' list was found but has
	no runs to download -- both are left for the caller to treat as unresolved.
	"""
	if not gsm_list:
		return {}

	# Get the SRA UIDs for these GSMs
	term = ' OR '.join(gsm_list)
	root = sraPostXml(SRA_ESEARCH_URL, {'db': 'sra', 'term': term, 'retmax': len(gsm_list) * 3})
	uids = [id_el.text for id_el in root.findall('.//Id')]
	if not uids:
		return {}
	time.sleep(GEO_SLEEP_SECONDS)

	# Each DocSum nests its own embedded XML document as text, once for the
	# experiment (title, platform, and library layout) and once for its runs
	# (each run's own accession)
	root = sraPostXml(SRA_ESUMMARY_URL, {'db': 'sra', 'id': ','.join(uids)})

	result = {}
	for doc_sum in root.findall('.//DocSum'):
		exp_xml_el  = doc_sum.find(".//Item[@Name='ExpXml']")
		runs_xml_el = doc_sum.find(".//Item[@Name='Runs']")
		if exp_xml_el is None or not exp_xml_el.text:
			continue
		exp_root = ET.fromstring(f'<root>{exp_xml_el.text}</root>')
		title_el = exp_root.find('.//Title')
		title = title_el.text if title_el is not None else ''
		gsm = title.split(':')[0].strip() if title.startswith('GSM') else None
		if gsm is None or gsm not in gsm_list:
			continue

		platform_el = exp_root.find('.//Platform')
		instrument_model = platform_el.get('instrument_model', '') if platform_el is not None else ''

		# LIBRARY_LAYOUT nests a single child element named for the layout
		# itself (<SINGLE/> or <PAIRED/>), rather than carrying it as text
		layout_el = exp_root.find('.//Library_descriptor/LIBRARY_LAYOUT')
		library_layout = layout_el[0].tag.lower() if layout_el is not None and len(layout_el) else ''

		srrs = []
		if runs_xml_el is not None and runs_xml_el.text:
			for run_el in ET.fromstring(f'<root>{runs_xml_el.text}</root>').findall('.//Run'):
				acc = run_el.get('acc')
				if acc:
					srrs.append(acc)

		result[gsm] = {'srrs': srrs, 'library_layout': library_layout, 'instrument_model': instrument_model}
	return result


def addMissingGeoSamples(infiles, outfile):
	"""
	For one GEO series' pluripotent sample TSV, query GEO directly for every
	member GSM of its underlying accession(s), and add back any GSM confirmed
	on GEO but genuinely absent from ARCHS4 -- checked against ARCHS4's full
	metadata table, not just this one series_id, since the same physical sample
	can be filed by ARCHS4 under a different but overlapping comma-joined key
	(e.g. GSE217421,GSE217424 vs GSE217423,GSE217424 for one cross-listed GSM).
	A gap sample is kept only if it passes the same pluripotent filter every
	ARCHS4 sample already had to pass. Every row, old and new, gets its own read
	count looked up from SRA (ncbi_total_reads); ARCHS4's own alignedreads figure
	is carried over for the samples it already had, and archs4_pct_mapped
	compares the two wherever both exist -- which is never the case for a gap
	row, since ARCHS4 has no alignedreads figure for a sample it never processed.

	Parameters:
	-----------
	infiles : tuple
		This series' pluripotent sample TSV (03-metadata_pluripotent), the
		full gzipped ARCHS4 sample metadata TSV, and the manual sample
		inclusion TSV, whose GSMs the filter admits here exactly as it does in
		filterPluripotentSamples
	outfile : str
		Path to this series' gap-filled sample TSV
	"""
	# Split infiles
	samples_file   = [x for x in infiles if 'pluripotent_samples' in x][0]
	metadata_file  = [x for x in infiles if 'sample_metadata' in x][0]
	inclusion_file = [x for x in infiles if 'manual_sample_inclusions' in x][0]

	# Get the hand-admitted samples
	included_gsms = pd.read_csv(inclusion_file, sep='\t', comment='#')['geo_accession'].tolist()

	# Read
	samples_dataframe = pd.read_csv(samples_file, sep='\t', keep_default_na=False, na_values=[], dtype={**text_dtype, 'sample_index': str})
	samples_dataframe['in_archs4'] = True
	series_id = samples_dataframe['series_id'].iloc[0]

	# Query GEO for every accession this series is cross-listed under -- a
	# comma-joined series_id is ARCHS4's own way of naming a GSM shared across
	# more than one GSE, so the series' true membership is the union of them
	geo_metadata = {}
	for accession in series_id.split(','):
		try:
			geo_metadata.update(fetchSeriesFamilySoft(accession))
		except Exception as e:
			print(f'[addMissingGeoSamples] {series_id}: could not fetch family SOFT for {accession}: {e}')
		time.sleep(GEO_SLEEP_SECONDS)

	# A GSM counts as a genuine ARCHS4 gap only if it is absent from ARCHS4
	# anywhere at all, not just absent from this exact series_id string
	archs4_dataframe = pd.read_csv(metadata_file, sep='\t', usecols=['geo_accession', 'alignedreads'], keep_default_na=False, na_values=[])
	known_anywhere = set(archs4_dataframe['geo_accession'])
	already_here = set(samples_dataframe['geo_accession'])
	gap_gsms = sorted(set(geo_metadata) - known_anywhere - already_here)

	# Carry ARCHS4's own alignedreads figure over for the samples it already had
	aligned_lookup = archs4_dataframe.set_index('geo_accession')['alignedreads'].to_dict()
	samples_dataframe['alignedreads'] = samples_dataframe['geo_accession'].map(aligned_lookup)

	# Build the gap candidates' own metadata, in the same field shape ARCHS4's
	# metadata table uses, so applyPluripotentFilter can run over them unchanged
	gap_rows = []
	for gsm in gap_gsms:
		meta = geo_metadata[gsm]
		if not meta['title']:
			continue
		gap_rows.append({
			'sample_index'        : '',
			'geo_accession'       : gsm,
			'series_id'           : series_id,
			'title'               : meta['title'],
			'source_name_ch1'     : meta['source_name_ch1'],
			'characteristics_ch1' : meta['characteristics_ch1'],
			'organism_ch1'        : meta['organism_ch1'],
			'library_strategy'    : meta['library_strategy'],
		})
	gap_dataframe = pd.DataFrame(gap_rows, columns=[
		'sample_index', 'geo_accession', 'series_id', 'title',
		'source_name_ch1', 'characteristics_ch1', 'organism_ch1', 'library_strategy'
	])

	# Filter, keeping a gap sample only if it would have qualified in the first
	# place
	confirmed_dataframe = applyPluripotentFilter(gap_dataframe, log_prefix='addMissingGeoSamples', included_gsms=included_gsms) if len(gap_dataframe) else gap_dataframe.reindex(columns=pluripotent_columns)
	confirmed_dataframe['in_archs4'] = False

	# Build
	result_dataframe = pd.concat([samples_dataframe, confirmed_dataframe], ignore_index=True)

	# Nullable Int64 rather than plain int64, since a gap row has no alignedreads
	# figure at all -- plain int64 has no way to hold that blank and would coerce
	# the whole column to float64 (a trailing ".0" on every real value)
	result_dataframe['alignedreads'] = result_dataframe['alignedreads'].astype('Int64')

	# Look up every sample's own read count from SRA in one batched query, old
	# and new alike, so archs4_pct_mapped below has a denominator to compare
	# ARCHS4's own alignedreads figure against
	read_counts = fetchSraTotalReads(result_dataframe['geo_accession'].tolist())
	result_dataframe['ncbi_total_reads'] = result_dataframe['geo_accession'].map(read_counts).astype('Int64')
	nr_unresolved = result_dataframe['ncbi_total_reads'].isna().sum()
	if nr_unresolved:
		print(f'[addMissingGeoSamples] {series_id}: {nr_unresolved:,} of {len(result_dataframe):,} '
			  f'samples had no resolvable SRA read count')

	# Compare ARCHS4's own alignedreads figure against the SRA total, wherever
	# both exist -- never the case for a gap row, which has no alignedreads
	result_dataframe['archs4_pct_mapped'] = (
		pd.to_numeric(result_dataframe['alignedreads'], errors='coerce') / result_dataframe['ncbi_total_reads'] * 100
	).round(2)

	print(f'[addMissingGeoSamples] {series_id}: {len(geo_metadata):,} GEO members, '
		  f'{len(gap_gsms):,} absent from ARCHS4, {len(confirmed_dataframe):,} passed the pluripotent filter '
		  f'-> {len(result_dataframe):,} total samples')

	# Write
	result_dataframe.to_csv(f'{outfile}.tmp', sep='\t', index=False)

	# Export
	os.rename(f'{outfile}.tmp', outfile)
	print(f'[addMissingGeoSamples] wrote {outfile}')


#############################################
########## 5. Perturbation classification
#############################################
# Transplanted verbatim from the same sandbox045 script with v18's flags resolved
# to enabled, on the same basis as the filter above: the comments record which
# GEO series each pattern was written against, and several of them record an
# approach that was tried and reverted.

# Populated by classifyPerturbationSamples from the S1.2 gene annotation table.
# Kept at module level because every resolution helper below needs them, and
# threading both through six call sites would obscure the transplanted logic.
valid_symbols = set()
synonyms = {}

stop_tokens = {
	'WT', 'WILDTYPE', 'WILD', 'TYPE', 'CONTROL', 'CONTROL1', 'CONTROL2', 'CTRL', 'CTRL1',
	'CTRL2', 'CNTRL', 'CNTL', 'SCR', 'SCRAMBLE', 'SCRAM', 'NC', 'NT', 'NTC',
	'NONE', 'MOCK', 'GFP', 'LUC', 'CAS9', 'EMPTY', 'VECTOR', 'RNA', 'DNA', 'SEQ', 'CELL',
	'CELLS', 'LINE', 'CLONE', 'REP', 'REP1', 'REP2', 'REP3', 'DAY', 'HOUR', 'HR', 'MIN',
	'UNTREATED', 'NOT', 'TREATED', 'ON', 'OFF', 'KO', 'MUT', 'NULL', 'HET', 'HOM', 'FLOX',
	'LOXP', 'OE',
}

# Tokens the synonym table maps to a real gene, but which in GEO free text almost
# always mean something else: ordinary words ("knock OUT" -> TCF23, "in CIS" ->
# CISH, "MINOR" -> NR4A3), lab jargon ("iPS" -> ISYNA1, "CTR" -> CALCR, "HDR" ->
# GATA3, "BFP" -> RNF112, "ENH" -> PDLIM5), a safe-harbour locus that is not
# itself the perturbation ("AAVS1" -> PPP1R12C), a family prefix that is not one
# member ("GATA" -> QRSL1), and one plain-wrong alias ("YAP" means YAP1, not
# YY1AP1). Disease/syndrome abbreviations are blocked too: a patient-derived line
# carrying a WBS/Rett/ALS mutation is not an engineered perturbation of
# ELN/MECP2/SOD1 and does not belong in this screen. "CHRNA" is a real previous
# symbol for CHRNA1, but GSE174043 uses "chRNA" as a lab abbreviation for
# chromatin-associated RNA-seq, not a gene mention.
alias_block = {
	'IPS', 'CTR', 'HDR', 'OUT', 'CIS', 'BFP', 'AAVS1', 'MINOR', 'ENH', 'GATA',
	'YAP', 'TED', 'WBS', 'RTT', 'ALS', 'CHRNA',
}

# BLAST/RFP/YFP are likewise only hazardous once aliases are resolved (they map to
# CD48/TRIM27 via the synonym table), so they fold in with the alias block.
stop_tokens |= alias_block | {'BLAST', 'RFP', 'YFP'}

# Colloquial protein names are what GEO titles actually use ("LSD1", "G9a",
# "OCT4", "BLIMP1", "TIP60"), but none are HGNC symbols, so validating tokens
# against the symbol table alone silently discarded those perturbations entirely.
# Aliases resolve through a synonym table keeping only unambiguous mappings -- a
# synonym that is itself a different real symbol, or that maps to more than one
# symbol, is dropped rather than guessed ("MLL2" has meant both KMT2B and KMT2D;
# "ARC"/"AR"/"ALB" are real genes AND aliases for others). The synonym and gene
# tables come from tf-database, passed in by classifyPerturbationSamples.

# A colloquial isoform-letter suffix (RUNX1a/RUNX1b/RUNX1c) doesn't match the bare
# symbol directly, nor via the synonym table (isoform variants aren't separately
# catalogued there), so a title naming the specific isoform used in a construct
# ("overexpression of RUNX1a") resolved 0 genes outright. Tightly scoped --
# letters+digits+single trailing A/B/C, and the base must already be a valid
# symbol -- a blind trailing-letter strip was tested and rejected: it produces
# false resolutions (e.g. "CELL" -> the real but wrong symbol CEL).
isoform_suffix_pat = re.compile(r"^([A-Z]+[0-9]+)[A-C]$")

# A small, hand-verified list of colloquial gene names missing from the shared
# gene_synonym_table.tsv -- kept here rather than edited into that external,
# shared table since each entry is a one-off case-by-case judgment. "GFI" -> GFI1
# confirmed from GSE57395's title context (a hematopoietic-TF-overexpression
# screen alongside GATA1/2/3, TAL1, LYL1, SPI1, RUNX1, FLI1, ERG, LMO2, CBFB, MYB).
manual_gene_aliases = {
	'GFI': 'GFI1',
}

# \bko\b/\bkd\b miss a gene name fused directly onto the suffix with no separator
# (e.g. "PCGF6KO1", "CHD8KO#2") -- \b finds no boundary between the preceding
# letter/digit and "ko"/"kd". The extra alternative matches that fused shape via
# lookaround instead.
_fused_suffix = r"(?<![a-z0-9])[a-z][a-z0-9]{1,9}k%s[0-9]*(?![a-z0-9])"
# \bko\b also misses the bare "dko"/"tko" (double-/triple-knockout) shorthand --
# same no-boundary problem, and the fused-suffix pattern above needs >=2 prefix
# characters, one short of "d"/"t" alone. Widened only to d/t, not every letter:
# a bare \b[a-z]ko\b would also catch RKO (the colon-cancer cell line), mKO (the
# mKusabira-Orange fluorophore) and LKO/cKO (the pLKO.1 shRNA vector), none of
# which mark a knockout.
# "knock-out"/"knock out" (hyphen or space) is as common in GEO as "knockout" -- GSE109786
# "NOXA knock-out H9" was skipped as having no perturbation without it. ko/dko/tko/kd are bounded by
# "not a letter/digit" rather than \b, since \b treats "_" as a word character and missed "UPF3B_KO, ESC".
ko_pat = re.compile(r"knock[- ]?out|(?<![a-z0-9])i?ko(?![a-z0-9])|crispr|sgrna|cas9|-/-|\bnull\b|(?<![a-z0-9])[dt]ko(?![a-z0-9])|" + (_fused_suffix % 'o'))

# \bsi[a-z0-9] / \bsh[a-z0-9]{2,} used to stand in for "siGENE"/"shGENE" tags, but
# they're far too permissive -- "Sigma" (the reagent vendor, extremely common in
# "treatment:" fields), "Sinai" (Mount Sinai), "signalling", "single", "short" all
# match. Gated instead: only counts as a KD tag if the letters right after si/sh
# spell out a real HGNC gene symbol.
# Same for "knock-down"/"knock down": GSE224358 "genotype: LIN28A knock-down" was skipped without it.
kd_pat = re.compile(r"sirna|shrna|knock[- ]?down|(?<![a-z0-9])kd(?![a-z0-9])|" + (_fused_suffix % 'd'))
# Bounded by "not a letter/digit" rather than \b, since \b treats "_" as a word character and so missed
# the very common "CHA15_siLIN28A_rep1" shape; an optional hyphen covers "sh-TRIM28".
prefixed_gene_pat = re.compile(r"(?<![A-Za-z0-9])(?:si|sh)-?([A-Za-z0-9]{2,10})(?![A-Za-z0-9])", re.IGNORECASE)

# Same fused-suffix gap as KO/KD above, but for "GENEOE" with no "K" (e.g.
# "KLF5OE") -- \boe[- ] alone misses it since \b finds no boundary between the
# gene letters and "oe". Validated against real gene symbols, same as the KD
# prefix check, since a bare "[a-z]+oe" suffix risks matching ordinary words
# (shoe, canoe, aloe...).
fused_oe_suffix_pat = re.compile(r"(?<![A-Za-z0-9])([A-Za-z][A-Za-z0-9]{1,9})OE[0-9]*(?![A-Za-z0-9])")
# "dox-inducible" and "tet-on" describe a DELIVERY system, not a direction: an
# inducible shRNA is a knockdown. Matching them typed all three GSE119700
# comparisons as KD+OE when their own characteristics read "shRNA transduction +
# doxycycline induction". Only wording that actually asserts overexpression counts.
oe_pat = re.compile(r"overexpress|\boe[- ]|transgene")
rescue_pat = re.compile(r"\brescue")

# Genotype markers that only count when a resolvable gene sits right next to them.
# "-/-"/"null" are already KO tags, but "RB1-/- A" / "CBX4-/- hESC" / "group: RB1-null"
# named the gene only in a title or a non-target key, so no gene resolved.
null_marker_pat = r"\(?\s*-/-\s*\)?|[\s_-]null(?![A-Za-z0-9])"
null_marker_after_pat = r"(?<![A-Za-z0-9])null[\s_-]+"
# Heterozygous loss ("ZMYND11 +/-", "EZH2 -/+ (Het)", "Het NKX2-5", "NSD1het") -- its own
# 'Het' tag so it never merges into the homozygous KO arm, and no longer pollutes the control arm.
het_symbol_pat = r"\s*\(?\s*(?:\+/-|-/\+)\s*\)?"
het_word_pat = r"[\s_-]?het(?:erozygous)?(?![A-Za-z0-9])"
het_word_after_pat = r"(?<![A-Za-z0-9])het(?:erozygous)?[\s_-]+"
# The bare word "het"/"heterozygous" also describes knocked-in point mutations ("het U2AF2 R149W",
# "CTBP1 heterozygous mutant"); only the +/- symbol is trusted in a sample that mentions one.
point_mutation_pat = re.compile(r"mutant|mutation|knock[- ]?in|(?<![a-z0-9])(?:p\.)?[acdefghiklmnpqrstvwy]\d{2,4}(?:[acdefghiklmnpqrstvwy*]|fs|del)(?![a-z0-9])|c\.\d")
# Acute degradation: a gene fused to a degron tag ("CTCF-FKBP", "PRDM14AID", "SETDB1-AID"),
# counted only in samples that received the degrader and not in the untreated arm.
degron_marker_pat = r"[\s_-]?(?:m?aid|fkbp(?:12)?(?:f36v)?|dtag|degron)(?![A-Za-z0-9])"
degron_treat_pat = re.compile(r"dtag|auxin|(?<![a-z])iaa(?![a-z])")
degron_untreated_pat = re.compile(r"(?:no|without|minus|-)[\s_-]*(?:auxin|iaa|dtag)|untreated")


def adjacentGenes(texts, marker, marker_after=None):
	"""Genes written directly before `marker` (or directly after `marker_after`)."""
	out = set()
	for text in texts:
		text = str(text)
		for m in re.finditer(r"(?<![A-Za-z0-9])([A-Za-z][A-Za-z0-9-]{0,14}?)(?:" + marker + r")", text, re.IGNORECASE):
			tok = m.group(1).strip('-')
			for t in [tok] + (tok.split('-') if '-' in tok else []):
				g = resolveSymbol(t.upper()) if len(t) >= 2 else None
				if g:
					out.add(g)
					break
		if marker_after:
			for m in re.finditer(marker_after + r"([A-Za-z][A-Za-z0-9-]{1,14})", text, re.IGNORECASE):
				g = resolveSymbol(m.group(1).upper())
				if g:
					out.add(g)
	return out

# "sg<GENE>" (a CRISPR guide RNA, e.g. "sgDDX6") is the guide-RNA analogue of
# si/shGENE above, but sat outside prefixed_gene_pat (which only checked si/sh) --
# so a knockout named only this way, with no separate structured genotype field,
# was invisible to is_ko and fell through to the control role.
sg_prefixed_gene_pat = re.compile(r"(?<![A-Za-z0-9])sg-?([A-Za-z0-9]{2,10})(?![A-Za-z0-9])", re.IGNORECASE)

# A perturbation tag sitting directly next to "control"/"ctrl" (e.g. "KLF5 OE
# control", "KLF5OEctrl") names the BASELINE arm of that experiment, not the
# perturbed one -- e.g. GSE169675/78 titles "Primed KLF5OEctrl rep1" for the
# control samples vs "Primed KLF5OE rep1" for the real overexpression samples.
# Without this, the control arm gets counted as the perturbation. The si/sh/sg
# alternative covers the RNA-prefix form ("siSPEN control") that the bare
# ko/kd/oe alternatives don't reach.
own_control_pat = re.compile(
	r"(?:ko|kd|oe)[\s_-]*(?:control|ctrl)|(?:control|ctrl)[\s_-]*(?:ko|kd|oe)"
	r"|(?:si|sh|sg)[a-z0-9]+[\s_-]*(?:control|ctrl)|knock[- ]?(?:down|out)[\s_-]*(?:control|ctrl)",
	re.IGNORECASE,
)

# A fluorescent or epitope tag fused to a gene name describes a READOUT, not a
# perturbation -- and a reporter is usually knocked into every sample of the
# series, controls included. Counting it as a perturbation therefore flips the
# controls into the perturbed arm and destroys the comparison outright: a
# "genotype/variation: Rex1-EGFP" H9 line had its Control_siRNA samples called
# ZFP42 perturbations, and "reporter transgene: Blimp1-tdTomato" did the same via
# PRDM1.
_tag_word = (
	r"egfp|gfp|tdtomato|mcherry|tomato|venus|yfp|cfp|rfp|bfp|mkate|mscarlet|dsred|"
	r"cerulean|katushka|luciferase|luc2|nanoluc|halotag|snap-?tag|flag|myc-?tag|"
	r"ha-?tag|v5|strep|his6"
)

# Only "reporter"/"fluoresc" keys are skipped wholesale -- NOT a bare "transgene:"
# key, since "transgene: SOX17" is a genuine overexpression target.
reporter_key_pat = re.compile(r"reporter|fluoresc", re.IGNORECASE)

# A fragment only begins a new characteristics field if it actually looks like
# "<short key>:". Anything else is the continuation of the previous value, which is
# how "target genes: EZH1, EZH2" kept losing EZH2 -- the " EZH2" fragment has no
# colon, so it was skipped outright. The length bound keeps a colon appearing
# mid-value (a "1:1000" dilution) from being mistaken for a key.
field_start_pat = re.compile(r"^\s*[A-Za-z][^:]{0,60}:")

# "<GENE> KO" / "<GENE>_KD" / "knockdown of <GENE>". When a tag has a candidate on
# BOTH sides ("ESC1_KD_ZZZ3_Rep1") the token AFTER the tag wins if it resolves --
# that is the target, and the leading token is the cell line. Otherwise the
# preceding token is taken ("EZH2 KO clone 3", where the trailing "clone" is a
# stop word and never resolves).
spaced_tag_pat = re.compile(
	r"(?<![A-Za-z0-9])(?:([A-Za-z][A-Za-z0-9-]{1,14})[\s_.-]+)?"
	r"(?:knock[\s_-]?out|knock[\s_-]?down|overexpress(?:ion|ing)?|ko|kd|oe"
	r"|sirna|shrna|sgrna"
	r")"
	r"(?:[\s_.-]+(?:of[\s_.]+)?([A-Za-z][A-Za-z0-9-]{1,14}))?(?![A-Za-z0-9])",
	re.IGNORECASE,
)

# Single letter + 1-2 digits ("C1", "C2", "A3", "B12") is the shape GEO submitters
# use for clone/well/line numbering, not a plausible real perturbation-target
# naming convention.
clone_number_pat = re.compile(r"^[A-Z]\d{1,2}$")

# Key pattern for the structured characteristics fields worth reading for a target.
target_key_pat = r"genotype|gene|target|ko\b|knockout|mutat|sirna|shrna|sgrna|knockdown|kd\b|overexpress|rescue"

# A handful of samples need their extracted target_genes corrected by hand -- not
# because extraction failed to find A gene, but because grouping several genuinely
# different conditions under the SAME target_genes label would silently merge them
# into one comparison. Found by the full manual review of all 190 comparisons;
# each entry documents why. An empty list reclassifies the sample as
# non-perturbation (falls to the control role, same effect as own_control_pat, for
# a case that pattern doesn't reach).
manual_target_genes_override = {
	# GSE123410: "CDK11 siRNA" resolves to CDK19 (whose previous symbol is CDK11); the
	# siRNAs target CDK11A/CDK11B, which share near-identical sequence.
	'GSM3502758': ['CDK11A', 'CDK11B'], 'GSM3502759': ['CDK11A', 'CDK11B'],
	'GSM3502760': ['CDK11A', 'CDK11B'], 'GSM3502761': ['CDK11A', 'CDK11B'],
	# GSE128437: two different CCNE1 shRNAs ("uCCNE1", "pCCNE1"), kept apart.
	'GSM3674851': ['CCNE1_U'], 'GSM3674854': ['CCNE1_U'], 'GSM3674857': ['CCNE1_U'],
	'GSM3674852': ['CCNE1_P'], 'GSM3674855': ['CCNE1_P'], 'GSM3674858': ['CCNE1_P'],
	# GSE67128: every sample carries the dox-inducible "tet-shLbc" (AKAP13) construct;
	# the untreated (no dox) arm is the control.
	'GSM1639784': [], 'GSM1639785': [], 'GSM1639786': [],
	# GSE112508: optogenetic culture conditions; F12/FGF2 come from media text, no perturbation.
	**{f'GSM{x}': [] for x in range(3071618, 3071633)},
	# GSE182391: dCas9-DNMT1 targeted methylation of FMR1, not a DNMT1 loss of function.
	# GSE171138: HERVH LNA knockdown in a CHD7-HA tagged line; CHD7 is the epitope-tagged allele, not a target.
	'GSM5219617': [], 'GSM5219618': [],
	# Targets named only by aliases the synonym table does not resolve:
	# GSE78508 "IMP1 knockdown" = IGF2BP1; GSE143496 "FAST shRNA KD" = FASTK;
	# GSE230388 "HIF1alpha/HIF1Beta knockdown" = HIF1A/ARNT, and "HILPS" = CLDN14-AS1 (LOC105369301, PMID 37992175);
	# GSE116930 KO iPSC lines named only in titles ("iPSC HES7-KO 1 [KO]").
	'GSM2071754': ['IGF2BP1'], 'GSM2071755': ['IGF2BP1'], 'GSM2071756': ['IGF2BP1'],
	'GSM4260776': ['FASTK'], 'GSM4260777': ['FASTK'],
	'GSM7221275': ['HIF1A'], 'GSM7221276': ['HIF1A'], 'GSM7221277': ['HIF1A'],
	'GSM7221278': ['ARNT'], 'GSM7221279': ['ARNT'], 'GSM7221280': ['ARNT'],
	'GSM7221320': ['CLDN14-AS1'], 'GSM7221321': ['CLDN14-AS1'], 'GSM7221322': ['CLDN14-AS1'],
	'GSM7221323': ['CLDN14-AS1'], 'GSM7221324': ['CLDN14-AS1'], 'GSM7221325': ['CLDN14-AS1'],
	'GSM3264465': ['HES7'], 'GSM3264466': ['HES7'], 'GSM3264467': ['HES7'],
	'GSM3264468': ['DLL3'], 'GSM3264469': ['DLL3'], 'GSM3264470': ['LFNG'], 'GSM3264471': ['LFNG'],
	'GSM3264472': ['MESP2'], 'GSM3264473': ['MESP2'],
	'GSM5528242': [], 'GSM5528243': [], 'GSM5528244': [],
	# GSE242904: one heterozygous ZNF263 KO sample was merged into a
	# 10-sample homozygous-KO group under the same "ZNF263" label.
	'GSM7774580': ['ZNF263_HET'],
	# GSE275368: 4 genuinely different ONECUT1 genotypes (heterozygous KO,
	# homozygous KO, het-KO+patient-deletion in cis, het-KO+patient-deletion
	# in trans) were all merged under plain "ONECUT1". Homozygous KO samples
	# (GSM8475650/651/652) are left with the default "ONECUT1" label -- the
	# plain knockout is the natural "ONECUT1_KO" baseline comparison.
	'GSM8475646': ['ONECUT1_HET'], 'GSM8475647': ['ONECUT1_HET'],
	'GSM8475648': ['ONECUT1_HET'], 'GSM8475649': ['ONECUT1_HET'],
	'GSM8475660': ['ONECUT1_HET_PAT1DEL_CIS'], 'GSM8475661': ['ONECUT1_HET_PAT1DEL_CIS'],
	'GSM8475662': ['ONECUT1_HET_PAT1DEL_CIS'], 'GSM8475663': ['ONECUT1_HET_PAT1DEL_CIS'],
	'GSM8475664': ['ONECUT1_HET_PAT1DEL_TRANS'], 'GSM8475665': ['ONECUT1_HET_PAT1DEL_TRANS'],
	'GSM8475666': ['ONECUT1_HET_PAT1DEL_TRANS'],
	# GSE246642: "CRISPRi XIST UT" is an uninduced dCas9-KRAB line with no
	# active knockdown -- not a real perturbation. "CRISPRi XIST Dox" is a
	# real but mechanistically distinct (inducible knockdown, not genetic
	# knockout) perturbation from "XIST KO" (left with the default label).
	'GSM7873905': [], 'GSM7873906': [], 'GSM7873907': [],
	'GSM7873908': ['XIST_CRISPRi_KD'], 'GSM7873909': ['XIST_CRISPRi_KD'], 'GSM7873910': ['XIST_CRISPRi_KD'],
	# GSE57395: extraction only ever captured the first-listed gene in
	# "overexpression of X and Y [and Z]" combinatorial-overexpression
	# titles, silently dropping the co-overexpressed partner(s) and merging
	# 5 genuinely multi-gene conditions into the plain "GATA2" group.
	'GSM1382017': sorted(['GATA2', 'ETV2']), 'GSM1382018': sorted(['GATA2', 'ETV2']),
	'GSM1382019': sorted(['GATA2', 'ERG']),
	'GSM1382020': sorted(['GATA2', 'TAL1']),
	'GSM1382037': sorted(['GATA2', 'TAL1', 'LMO2']),
	# GSE242105: "RBFOX2 total knockdown" and "RBFOX2 isoform knockdown"
	# (further split into the N-short and N-long isoforms by title) are 3
	# genetically distinct constructs merged under plain "RBFOX2".
	'GSM8891270': ['RBFOX2_NSHORT'], 'GSM8891273': ['RBFOX2_NSHORT'],
	'GSM8891277': ['RBFOX2_NSHORT'], 'GSM8891281': ['RBFOX2_NSHORT'],
	'GSM8891271': ['RBFOX2_NLONG'], 'GSM8891274': ['RBFOX2_NLONG'],
	'GSM8891278': ['RBFOX2_NLONG'], 'GSM8891282': ['RBFOX2_NLONG'],
	# GSE168000/168002: SMARCA4_KO's own perturbation arm mixes "Naive BRG1
	# KO" (2) and "Re-Priming BRG1 KO" (3) -- two different pluripotency-
	# transition states, not caught by the pluripotency-state control-matching
	# fix in the manifest stage (that fix only handles a control-pool mismatch,
	# not the perturbation arm mixing states itself). "Re-Priming" samples left
	# unlabeled ("SMARCA4") keep the default Naive-only comparison; only the
	# Re-Priming ones are relabeled.
	'GSM5121460': ['SMARCA4_REPRIMING'], 'GSM5121461': ['SMARCA4_REPRIMING'], 'GSM5121462': ['SMARCA4_REPRIMING'],
	# GSE122118: FLCN_KO's perturbation arm mixes true FLCN-null cells with
	# two different FLCN-KO+AAVS1-FLCN-GFP rescue-construct states (dox
	# induced vs not) -- the rescued samples should look more WT-like,
	# diluting the true null signal. True-KO samples (varying culture media)
	# keep the default "FLCN" label.
	'GSM3455698': ['FLCN_RESCUE_DOX'], 'GSM3455704': ['FLCN_RESCUE_DOX'],
	'GSM3455705': ['FLCN_RESCUE_NODOX'], 'GSM3455706': ['FLCN_RESCUE_NODOX'],
	# GSE76626/GSE81674: EZH2_KO's perturbation arm mixes true "EZH2 -/-
	# (Null)" with "EZH2 -/- +EZH2 (Null + EZH2)" rescue. Null samples keep
	# the default "EZH2" label.
	'GSM2029379': ['EZH2_RESCUE'], 'GSM2029380': ['EZH2_RESCUE'], 'GSM2029381': ['EZH2_RESCUE'],
	# GSE189944: "KDM1A_KO+Rescue" merges two different rescue-transgene tag
	# variants (3XT7-KDM1A+2a vs 3XT7-ubKDM1A) under one label; neither is a
	# true unrescued KO, so both need their own label rather than one
	# defaulting to plain "KDM1A".
	'GSM5710296': ['KDM1A_RESCUE_2A'], 'GSM5710297': ['KDM1A_RESCUE_2A'],
	'GSM5710298': ['KDM1A_RESCUE_2A'], 'GSM5710299': ['KDM1A_RESCUE_2A'],
	'GSM5710300': ['KDM1A_RESCUE_UB'], 'GSM5710301': ['KDM1A_RESCUE_UB'],
	'GSM5710302': ['KDM1A_RESCUE_UB'], 'GSM5710303': ['KDM1A_RESCUE_UB'], 'GSM5710304': ['KDM1A_RESCUE_UB'],
	# GSE94696: POLR3G_KD's perturbation arm has 2 HS360(46,XY)-background
	# samples plus 1 H9(46,XX)-background sample, but the series only has an
	# HS360-background control -- the H9 sample has no valid matched control
	# at all. Relabeled to its own single-sample bucket (below the DESeq2
	# minimum on its own) so the HS360-matched pair forms a clean 2-vs-2
	# comparison instead of being diluted by an uncontrolled third sample.
	'GSM2481033': ['POLR3G_H9BACKGROUND'],
}

# Column order of the classified table, matching sandbox045's v18 file exactly,
# with the derived group label appended so parity stays checkable on the first ten.
classified_columns = [
	'sample_index', 'geo_accession', 'series_id', 'sample_role', 'perturbation_type',
	'target_genes', 'title', 'source_name', 'characteristics', 'line_context',
	'in_archs4', 'alignedreads', 'ncbi_total_reads', 'archs4_pct_mapped',
]


def sanitiseName(s):
	"""
	Make a value safe to use in a file path. Ported verbatim from sandbox045's
	manifest stage, so tokens match the comparison names already on disk there.

	Parameters:
	-----------
	s : str
		A series_id or target-gene string, possibly comma-joined

	Returns:
	--------
	The sanitised string, with commas becoming hyphens.
	"""
	s = str(s).replace(',', '-')
	s = re.sub(r"[^A-Za-z0-9_.+-]", '_', s)
	return s


def buildSynonymLookup(synonym_file, gene_name_file):
	"""
	Build the unambiguous gene-synonym lookup from the shared tf-perturbseq gene
	tables. Requires valid_symbols to be populated first.

	Parameters:
	-----------
	synonym_file : str
		tf-database gene synonym table (gene_id, synonym)
	gene_name_file : str
		tf-database gene table (gene_id, gene_name)

	Returns:
	--------
	A dict mapping an uppercased synonym to its official symbol.
	"""
	# Read
	synonym_dataframe = pd.read_csv(synonym_file, sep='\t')
	gene_name_dataframe = pd.read_csv(gene_name_file, sep='\t', usecols=['gene_id', 'gene_name'])

	# Merge
	merged_dataframe = synonym_dataframe.merge(gene_name_dataframe, on='gene_id', how='inner')
	merged_dataframe['syn_u'] = merged_dataframe['synonym'].astype(str).str.upper()
	merged_dataframe['sym_u'] = merged_dataframe['gene_name'].astype(str).str.upper()

	# Filter to unambiguous mappings only: <=2 characters collides with
	# plate/clone/lane labels ("CD", "B1", "A3"); a synonym that is itself a
	# different real symbol, or that maps to more than one symbol, is dropped
	merged_dataframe = merged_dataframe[merged_dataframe['sym_u'].isin(valid_symbols)]
	merged_dataframe = merged_dataframe[merged_dataframe['syn_u'].str.len() >= 3]
	merged_dataframe = merged_dataframe[~(merged_dataframe['syn_u'].isin(valid_symbols) & (merged_dataframe['syn_u'] != merged_dataframe['sym_u']))]
	merged_dataframe = merged_dataframe[merged_dataframe.groupby('syn_u')['sym_u'].transform('nunique') == 1]

	return dict(zip(merged_dataframe['syn_u'], merged_dataframe['sym_u']))


def resolveSymbol(tok_u):
	"""Official HGNC symbol for an uppercased token, or None if it isn't a gene."""
	if tok_u in stop_tokens:
		return None
	if tok_u in valid_symbols:
		return tok_u
	m = isoform_suffix_pat.match(tok_u)
	if m and m.group(1) in valid_symbols:
		return m.group(1)
	if tok_u in manual_gene_aliases:
		candidate = manual_gene_aliases[tok_u]
		if candidate in valid_symbols:
			return candidate
	return synonyms.get(tok_u)


def hasValidatedPrefix(title, source_name, pattern):
	"""True if the letters after an si/sh/sg prefix spell a real gene symbol."""
	for field in (title, source_name):
		for m in pattern.finditer(str(field).upper()):
			if resolveSymbol(m.group(1).upper()):
				return True
	return False


def isReporterTagged(value, tok):
	"""True if `tok` sits directly against a fluorophore/epitope tag in `value`
	(e.g. "Rex1-EGFP", "EGFP-SOX2") -- a tagged allele, not a perturbation."""
	pat = re.compile(
		rf"(?<![A-Za-z0-9])(?:{re.escape(tok)}[-_ ]?(?:{_tag_word})"
		rf"|(?:{_tag_word})[-_ ]?{re.escape(tok)})(?![A-Za-z0-9])",
		re.IGNORECASE,
	)
	return bool(pat.search(value))


def splitCharacteristics(characteristics):
	"""Split a characteristics string into fields, treating a comma-separated
	fragment with no key as a continuation of the previous value."""
	fields = []
	for frag in str(characteristics).split(','):
		if fields and not field_start_pat.search(frag):
			fields[-1] += ',' + frag
		else:
			fields.append(frag)
	return fields


def iterGeneTokens(text):
	"""Candidate gene tokens. Hyphenated symbols (NKX2-5, HLA-A) are yielded
	whole, then split, so a hyphen-joined pair ('EZH1-EZH2') resolves to both
	members while a genuinely hyphenated symbol still resolves to itself."""
	for raw in re.findall(r"[A-Za-z][A-Za-z0-9-]{1,14}", text):
		raw = raw.strip('-')
		if not raw:
			continue
		yield raw
		if '-' in raw:
			for part in raw.split('-'):
				if len(part) >= 2:
					yield part


def spacedTagGenes(field):
	"""Genes named beside a separator-delimited perturbation tag."""
	out = set()
	for m in spaced_tag_pat.finditer(str(field)):
		before, after = m.group(1), m.group(2)
		g = resolveSymbol(after.upper()) if after else None
		if not g and before:
			g = resolveSymbol(before.upper())
		if g:
			out.add(g)
	return out


def extractKeyValue(characteristics, key_pat):
	"""Values of the characteristics keys matching key_pat, skipping reporter keys."""
	out = []
	for kv in splitCharacteristics(characteristics):
		if ':' not in kv:
			continue
		k, v = kv.split(':', 1)
		if reporter_key_pat.search(k):
			continue
		if re.search(key_pat, k.strip().lower()):
			out.append(v.strip())
	return out


# Used only by the last-resort characteristics scan in extractGenes
perturbation_value_pat = re.compile(r"sirna|shrna|sgrna|knock[- ]?(?:down|out)|\bk[do]\b|crispri", re.IGNORECASE)
# Leading boundary left open on luc/gfp/nt so prefixed control tags ("shLUC", "siGFP", "shNT") also match
control_value_pat = re.compile(r"control|ctrl|non[- ]?target|scrambl|\bscr\b|(?:\b|sh|si|sg)nt\b|non[- ]specific|empty|luciferase|luc\b|gfp\b", re.IGNORECASE)
fallback_stop_words = {'FOR', 'AND', 'THE', 'WITH', 'OF', 'TO', 'IN', 'ON', 'BY', 'AS', 'AT', 'OR', 'FIRST', 'SECOND', 'THIRD',
					   'CELL', 'CELLS', 'RNA', 'LV', 'KD', 'KO', 'SIRNA', 'SIRNAS', 'SHRNA', 'SGRNA', 'TRANSDUCED', 'TREATED', 'TRANSFECTED'}


def extractGenes(characteristics, title, source_name=''):
	"""
	Resolve the perturbation target gene(s) for one sample.

	Parameters:
	-----------
	characteristics : str
		The raw characteristics value
	title : str
		The sample title
	source_name : str
		The sample source name

	Returns:
	--------
	A sorted list of official HGNC symbols.
	"""
	genes = set()

	# Get genes from the structured characteristics fields
	for v in extractKeyValue(characteristics, target_key_pat):
		for tok in iterGeneTokens(v):
			if isReporterTagged(v, tok):
				continue
			g = resolveSymbol(tok.upper())
			if g:
				genes.add(g)

	# Get genes named by an sh/si/sg prefix in the title or a characteristics value ("expression: shDAP5"), or an OE tag in the title
	for m in re.finditer(r"(?<![A-Za-z0-9])(?:sh|si|sg)-?([A-Za-z0-9]{2,10})(?![A-Za-z0-9])", " ".join([str(title)] + [kv.split(":", 1)[-1] for kv in splitCharacteristics(characteristics)]).upper(), re.IGNORECASE):
		g = resolveSymbol(m.group(1).upper())
		if g:
			genes.add(g)
	for m in re.finditer(r"\bOE[- ]([A-Za-z0-9]{2,10})\b", str(title).upper()):
		g = resolveSymbol(m.group(1).upper())
		if g:
			genes.add(g)

	# Get genes from fused "<GENE>KO<clone digits>" / "<GENE>KD" / "<GENE>OE"
	# tokens glued onto the gene name with no separator, e.g. "PCGF6KO1_rep1" --
	# distinct from the sh/si/sg/OE prefixes above, which put the tag first
	for field in (title, source_name):
		for m in re.finditer(r"(?<![A-Za-z0-9])([A-Za-z][A-Za-z0-9]{1,9})K[OD][0-9]*(?![A-Za-z0-9])", str(field).upper()):
			g = resolveSymbol(m.group(1).upper())
			if g:
				genes.add(g)
		for m in fused_oe_suffix_pat.finditer(str(field).upper()):
			g = resolveSymbol(m.group(1).upper())
			if g:
				genes.add(g)

	# Separator-delimited "<GENE> KO" / "knockout of <GENE>", read from free text
	# ONLY as a last resort. Structured metadata outranks free-text parsing:
	# "H9_KO_NGN2" alongside "genotype: UBE3A KO" names the NGN2 induction tool,
	# not the target, and reading it would mislabel the comparison as a NEUROG2
	# knockout.
	if not genes:
		for field in (title, source_name):
			genes |= spacedTagGenes(field)

	# Last resort: any characteristics value carrying a knockdown/knockout tag, whatever its key
	# ("transfection: CDK11 siRNA", "treatment: UBR5 siRNA", "expression: ATF7IP shRNA" -- keys
	# target_key_pat does not list). Values describing a control arm are skipped ("NT shRNA as a
	# control to compare with ATF7IP shRNA-treated cells" would otherwise give the control ATF7IP),
	# and so are English words that happen to be gene aliases ("shRNA KD for uCCNE1" gave WWOX via
	# its alias FOR). Skipped when the title itself marks a control arm: GSE242348's shLUC control
	# samples carry a copy-pasted "treatment: shRNA targetting HNRNPU"
	if not genes and not control_value_pat.search(str(title)):
		for kv in splitCharacteristics(characteristics):
			if ':' not in kv:
				continue
			k, v = kv.split(':', 1)
			if reporter_key_pat.search(k) or not perturbation_value_pat.search(v) or control_value_pat.search(v):
				continue
			for tok in iterGeneTokens(v):
				if tok.upper() in fallback_stop_words or isReporterTagged(v, tok):
					continue
				g = resolveSymbol(tok.upper())
				if g:
					genes.add(g)

	# Filter out clone-number tokens: "genotype: TP53 KO C2 ESC" resolved BOTH
	# TP53 and C2 (a real HGNC symbol, Complement C2) -- but C2 was naming the
	# second of several independent CRISPR clones, not a second target. Applied
	# only when it would DROP a token alongside another already-resolved gene, so
	# a genuine standalone short-symbol perturbation is still admitted.
	if len(genes) > 1:
		genes = {g for g in genes if not clone_number_pat.match(g)} or genes

	return sorted(genes)


def perturbationType(row):
	"""The "+"-joined perturbation tags carried by one sample."""
	tags = []
	if row['is_ko']:
		tags.append('KO')
	if row['is_kd']:
		tags.append('KD')
	if row['is_oe']:
		tags.append('OE')
	if row['is_rescue']:
		tags.append('Rescue')
	if row.get('is_het', False):
		tags.append('Het')
	if row.get('is_degron', False):
		tags.append('Degron')
	return '+'.join(tags) if tags else ''


def classifyPerturbationSamples(infiles, outfile):
	"""
	Classify one series' samples as a genetic perturbation or its matched
	control, resolve the target gene(s), and keep the series only if it has at
	least min_series_samples samples and at least one identifiable perturbation
	-- both counted over every sample the series has, gap samples included,
	since a gap sample still documents what the series contains even before it
	has counts of its own.

	A series that fails either gate still gets its declared output file,
	written as an empty (header-only) table, so job_scheduler's own
	skip-if-exists check keeps working on a re-invocation; the reason lives in
	a sidecar file next to it rather than a shared log every series' job would
	otherwise have to write to concurrently.

	Parameters:
	-----------
	infiles : tuple
		This series' gap-filled sample TSV (04-metadata_pluripotent_geo), the
		ARCHS4 gene annotation TSV, and the tf-database synonym and gene tables
	outfile : str
		Path to this series' classified sample TSV
	"""
	global valid_symbols, synonyms

	# Split infiles
	samples_file = [x for x in infiles if 'geo_samples' in x][0]
	gene_file    = [x for x in infiles if 'gene_annotations' in x][0]
	synonym_file   = [x for x in infiles if 'gene_synonym_table' in x][0]
	gene_name_file = [x for x in infiles if 'ESC_DE-gene_table' in x][0]

	# Read
	samples_dataframe = pd.read_csv(samples_file, sep='\t', keep_default_na=False, na_values=[], dtype=text_dtype)
	gene_dataframe = pd.read_csv(gene_file, sep='\t', keep_default_na=False, na_values=[])
	series_id = samples_dataframe['series_id'].iloc[0]

	# Build the symbol set and synonym lookup used by every resolution helper
	valid_symbols = set(x.upper() for x in gene_dataframe['gene_name'])
	synonyms = buildSynonymLookup(synonym_file, gene_name_file)

	# Build the free-text field the perturbation tags are matched against
	blob = (
		samples_dataframe['title'] + ' | ' + samples_dataframe['source_name'] + ' | ' + samples_dataframe['characteristics']
	).str.lower()

	# Get the perturbation tags, with the si/sh/sg and fused-OE forms validated
	# against real gene symbols rather than matched as bare text
	samples_dataframe['is_ko'] = blob.str.contains(ko_pat, regex=True, na=False) | [
		hasValidatedPrefix(t, s, sg_prefixed_gene_pat) for t, s in zip(samples_dataframe['title'], samples_dataframe['source_name'])
	]
	samples_dataframe['is_kd'] = blob.str.contains(kd_pat, regex=True, na=False) | [
		hasValidatedPrefix(t, s, prefixed_gene_pat) for t, s in zip(samples_dataframe['title'], samples_dataframe['source_name'])
	]
	samples_dataframe['is_oe'] = blob.str.contains(oe_pat, regex=True, na=False) | [
		hasValidatedPrefix(t, s, fused_oe_suffix_pat) for t, s in zip(samples_dataframe['title'], samples_dataframe['source_name'])
	]
	samples_dataframe['is_rescue'] = blob.str.contains(rescue_pat, regex=True, na=False)

	# Get the gene-adjacent null / heterozygous / degron markers
	texts = [
		[t, s] + [kv.split(':', 1)[-1] for kv in splitCharacteristics(c)]
		for t, s, c in zip(samples_dataframe['title'], samples_dataframe['source_name'], samples_dataframe['characteristics'])
	]
	null_genes = [adjacentGenes(x, null_marker_pat, null_marker_after_pat) for x in texts]
	point_mutation_hit = blob.str.contains(point_mutation_pat, regex=True, na=False)
	het_genes = [
		adjacentGenes(x, het_symbol_pat) | (set() if pm else adjacentGenes(x, het_word_pat, het_word_after_pat))
		for x, pm in zip(texts, point_mutation_hit)
	]
	degron_treated = blob.str.contains(degron_treat_pat, regex=True, na=False) & ~blob.str.contains(degron_untreated_pat, regex=True, na=False)
	degron_genes = [adjacentGenes(x, degron_marker_pat) if d else set() for x, d in zip(texts, degron_treated)]
	samples_dataframe['is_het'] = [len(x) > 0 for x in het_genes]
	samples_dataframe['is_degron'] = [len(x) > 0 for x in degron_genes]

	# Filter out a tag sitting directly next to "control"/"ctrl", which names the
	# baseline arm of that experiment rather than the perturbed one
	own_control_hit = blob.str.contains(own_control_pat, regex=True, na=False)
	samples_dataframe['is_ko'] = samples_dataframe['is_ko'] & ~own_control_hit
	samples_dataframe['is_kd'] = samples_dataframe['is_kd'] & ~own_control_hit
	samples_dataframe['is_oe'] = samples_dataframe['is_oe'] & ~own_control_hit
	samples_dataframe['is_het'] = samples_dataframe['is_het'] & ~own_control_hit

	# Get the target genes, then apply the hand-curated relabelings
	samples_dataframe['target_genes'] = [
		extractGenes(c, t, s) for c, t, s in
		zip(samples_dataframe['characteristics'], samples_dataframe['title'], samples_dataframe['source_name'])
	]
	# Fall back on the marker-adjacent genes when nothing else resolved
	samples_dataframe['target_genes'] = [
		genes if genes else sorted(n | h | d)
		for genes, n, h, d in zip(samples_dataframe['target_genes'], null_genes, het_genes, degron_genes)
	]
	samples_dataframe['target_genes'] = [
		manual_target_genes_override.get(gsm, genes)
		for gsm, genes in zip(samples_dataframe['geo_accession'], samples_dataframe['target_genes'])
	]

	# A named gene target is required to count as a perturbation, which drops
	# generic "inducible system" mentions that specify no gene
	samples_dataframe['n_target_genes'] = samples_dataframe['target_genes'].apply(len)
	samples_dataframe['is_perturbation'] = (
		(samples_dataframe['is_ko'] | samples_dataframe['is_kd'] | samples_dataframe['is_oe'] | samples_dataframe['is_rescue']
		 | samples_dataframe['is_het'] | samples_dataframe['is_degron'])
		& (samples_dataframe['n_target_genes'] > 0)
	)

	samples_dataframe['perturbation_type'] = samples_dataframe.apply(perturbationType, axis=1)
	samples_dataframe.loc[~samples_dataframe['is_perturbation'], 'perturbation_type'] = ''
	samples_dataframe['target_genes'] = samples_dataframe.apply(
		lambda r: r['target_genes'] if r['is_perturbation'] else [], axis=1
	)
	samples_dataframe['sample_role'] = samples_dataframe['is_perturbation'].map({True: 'perturbation', False: 'control'})
	samples_dataframe['target_genes'] = samples_dataframe['target_genes'].apply(lambda g: ','.join(g))

	# Gate on the series as a whole, counting every sample it has (gap samples
	# included) toward both checks
	nr_samples = len(samples_dataframe)
	has_perturbation = (samples_dataframe['sample_role'] == 'perturbation').any()
	if nr_samples < min_series_samples:
		skip_reason = f'only {nr_samples} samples (< {min_series_samples})'
	elif not has_perturbation:
		skip_reason = 'no identifiable perturbation'
	else:
		skip_reason = None

	if skip_reason is not None:
		pd.DataFrame(columns=classified_columns + ['group']).to_csv(f'{outfile}.tmp', sep='\t', index=False)
		os.rename(f'{outfile}.tmp', outfile)
		with open(outfile.replace('-annotated.tsv', '-skip_reason.txt'), 'w') as f:
			f.write(f'{series_id}\t{skip_reason}\n')
		print(f'[classifyPerturbationSamples] {series_id}: skipped -- {skip_reason}')
		return

	# Build the condition group label, which names the arm a sample belongs to
	# within its own series (e.g. control, TCF12_KO, DNMT3A-DNMT3B_KO). Commas are
	# sanitised out so the label stays safe to use in a path.
	result_dataframe = samples_dataframe[classified_columns].copy().sort_values(
		['series_id', 'sample_role'], ascending=[True, False]
	)
	result_dataframe['group'] = [
		'control' if role == 'control' else f'{sanitiseName(genes)}_{ptype}'
		for role, genes, ptype in
		zip(result_dataframe['sample_role'], result_dataframe['target_genes'], result_dataframe['perturbation_type'])
	]

	print(f'[classifyPerturbationSamples] {series_id}: {len(result_dataframe):,} samples '
		  f'({(result_dataframe["sample_role"]=="perturbation").sum():,} perturbation, '
		  f'{(result_dataframe["sample_role"]=="control").sum():,} control), '
		  f'{result_dataframe["group"].nunique():,} groups')

	# Write
	result_dataframe.to_csv(f'{outfile}.tmp', sep='\t', index=False)

	# Export
	os.rename(f'{outfile}.tmp', outfile)
	print(f'[classifyPerturbationSamples] wrote {outfile}')

#############################################
########## 6. Samples by GEO series
#############################################

def writeSeriesSamples(infile, outfile, additional_params):
	"""
	Write one GEO series' classified samples to its own file.

	Parameters:
	-----------
	infile : str
		Path to the classified sample TSV
	outfile : str
		Path to this series' sample TSV
	additional_params : str
		The unsanitised series_id, passed explicitly since sanitiseName is not
		reversible from the filename (a hyphen could come from either a comma or
		a literal hyphen)
	"""
	series_id = additional_params

	# Read
	samples_dataframe = pd.read_csv(infile, sep='\t', keep_default_na=False, na_values=[])

	# Filter to this series
	result_dataframe = samples_dataframe[samples_dataframe['series_id'] == series_id]

	if len(result_dataframe) == 0:
		raise ValueError(f'[writeSeriesSamples] no samples for series {series_id!r}')

	# Write
	result_dataframe.to_csv(f'{outfile}.tmp', sep='\t', index=False)

	# Export
	os.rename(f'{outfile}.tmp', outfile)
	print(f'[writeSeriesSamples] {series_id}: {len(result_dataframe)} samples '
		  f'({(result_dataframe["sample_role"]=="perturbation").sum()} perturbation, '
		  f'{(result_dataframe["sample_role"]=="control").sum()} control) -> {outfile}')

#############################################
########## 7. Series counts
#############################################

def extractSeriesCounts(infiles, outfile, series_key):
	"""
	Write one GEO series' gene x sample count matrix, for exactly the samples
	the manual review approved for it (review['groups']), reading the ARCHS4
	expression matrix by H5 sample_index.

	Parameters:
	-----------
	infiles : tuple
		This series' filtered sample TSV (04-metadata_pluripotent_geo),
		the ARCHS4 gene annotation TSV, the ARCHS4 human_gene H5 file, and the
		series review JSON
	outfile : str
		Path to this series' gzipped counts TSV
	series_key : str
		The review's hyphen-joined series key (also this series' sanitised
		name), passed explicitly since it cannot be recovered from outfile
		alone for a merged series -- sanitiseName's comma-to-hyphen
		substitution is not reversible
	"""
	# Split infiles
	classified_file = [x for x in infiles if x.endswith('-geo_samples.tsv')][0]
	gene_file       = [x for x in infiles if 'gene_annotations' in x][0]
	map_file        = [x for x in infiles if 'canonical_gene_map' in x][0]
	h5_file         = [x for x in infiles if x.endswith('.h5')][0]
	review_file     = [x for x in infiles if isSeriesReviewFile(x)][0]

	# Read the review, and take this series' curated GSM -> group mapping as the
	# authoritative sample set
	doc = readSeriesReview(review_file)
	gsms = sorted(doc['groups'])

	# Read the filtered sample TSV, keyed by GSM, for the H5 sample_index every
	# GSM above needs to be looked up by
	classified_dataframe = pd.read_csv(classified_file, sep='\t', keep_default_na=False, na_values=[], dtype={'geo_accession': str, 'sample_index': str})
	index_lookup = dict(zip(classified_dataframe['geo_accession'], classified_dataframe['sample_index']))

	missing = [x for x in gsms if index_lookup.get(x, '') == '']
	if missing:
		raise ValueError(f'[extractSeriesCounts] {series_key}: no H5 sample_index for {missing}')
	sample_indices = [int(index_lookup[x]) for x in gsms]

	# Read gene annotations, which name the row index of every count matrix
	gene_dataframe = pd.read_csv(gene_file, sep='\t', keep_default_na=False, na_values=[])

	# Open the H5 and check the axes line up before any read is attempted
	f = h5py.File(h5_file, 'r')
	expression = f['data/expression']
	nr_genes, nr_h5_samples = expression.shape
	if len(gene_dataframe) != nr_genes:
		raise ValueError(f'[extractSeriesCounts] {series_key}: gene annotation has {len(gene_dataframe):,} rows, H5 has {nr_genes:,} genes')
	if min(sample_indices) < 0 or max(sample_indices) >= nr_h5_samples:
		raise ValueError(f'[extractSeriesCounts] {series_key}: sample_index outside the H5 sample axis of {nr_h5_samples:,} columns')

	# Read one sample per call, in ascending H5 order so the reads walk the file
	# forwards, then restore the GSM order for the output columns
	read_order = np.argsort(sample_indices)
	count_matrix = np.empty((nr_genes, len(sample_indices)), dtype=np.uint32)
	for position in read_order:
		count_matrix[:, position] = expression[:, sample_indices[position]]

	# Build, keying rows on gene_id since gene_name is not unique
	result_dataframe = pd.DataFrame(count_matrix, columns=gsms)
	result_dataframe.insert(0, 'gene_id', gene_dataframe['gene_id'].tolist())

	# Collapse alternate-haplotype and patch loci onto their primary gene_id
	map_dataframe = pd.read_csv(map_file, sep='\t', keep_default_na=False, na_values=[], usecols=['gene_id', 'canonical_gene_id'])
	result_dataframe = collapseAlternateLoci(result_dataframe, map_dataframe)

	# Write. Compression is named rather than inferred, since the temporary name
	# ends in .tmp and pandas would otherwise write it out uncompressed
	result_dataframe.to_csv(f'{outfile}.tmp', sep='\t', index=False, compression='gzip')

	# Export
	os.rename(f'{outfile}.tmp', outfile)
	writeStamp(outfile, countsStamp(gsms))
	print(f'[extractSeriesCounts] {series_key}: {len(gsms)} samples, {nr_genes:,} genes collapsed to {len(result_dataframe):,} -> {outfile}')

#############################################
########## 8. Reprocessing classification
#############################################

def classifySeriesReprocessing(infiles, outfile):
	"""
	Flag one GEO series for full FASTQ-based reprocessing rather than
	H5-based counts extraction. A series is flagged if any one of its samples
	is either absent from ARCHS4 (in_archs4 == False) or has a suspiciously
	low mapping rate (archs4_pct_mapped < min_archs4_pct_mapped, a blank/NaN
	rate counted as low since a missing mapping stat is itself a data
	problem, not evidence the sample is fine). One bad sample is treated as
	reason to distrust the whole series rather than just that sample --
	failed runs tend to cluster within a series (shared batch, protocol, or
	library prep) rather than fail independently, so the cheaper per-sample
	fix is deliberately not taken here.

	Runs for every series with a classified sample TSV, independent of
	review status, so the flag is already sitting there the moment a series
	gets approved rather than computed on demand. Fully decoupled from the
	review JSON/artifact -- this reads only ARCHS4-derived columns already
	on disk, and writes nowhere the review side would need to know about.

	Parameters:
	-----------
	infiles : list
		This series' filtered sample TSV (04-metadata_pluripotent_geo; the 05 classifier
		output is empty for a series the classifier skipped), and the manual reprocessing
		TSV (geo_accession, series_id, reason) of samples forced into reprocessing -- e.g.
		an ARCHS4 sample whose counts are corrupted although its mapping rate looks normal
	outfile : str
		Path to this series' reprocessing classification JSON
	"""
	# The series key is taken from outfile's own name rather than the TSV's
	# series_id column, which is comma-joined for a merged series (e.g.
	# "GSE154688,GSE154691") and would not match the hyphen-joined key this
	# pipeline uses everywhere else (e.g. "GSE154688-GSE154691")
	series_key = os.path.basename(outfile).replace('archs4-', '', 1).replace('-classification.json', '')

	# Read. A skipped series (classifyPerturbationSamples dropped it) still
	# has a header-only file here, which reads as zero rows and classifies
	# as needing no reprocessing -- true, if trivially so, since there are no
	# samples flowing anywhere downstream for it to matter
	infile = [x for x in infiles if x.endswith('-geo_samples.tsv')][0]
	manual_file = [x for x in infiles if x.endswith('-manual_reprocess.tsv')][0]
	samples_dataframe = pd.read_csv(infile, sep='\t', keep_default_na=False, na_values=[], dtype={'geo_accession': str})
	manual_reasons = dict(pd.read_csv(manual_file, sep='\t', dtype=str, keep_default_na=False)[['geo_accession', 'reason']].values)

	# A blank in_archs4 never occurs, but archs4_pct_mapped is blank for every
	# gap sample (no alignedreads to compute it from) -- coerced to NaN rather
	# than relying on this file's own blank-as-empty-string convention
	in_archs4 = samples_dataframe['in_archs4'].astype(str).str.lower() == 'true'
	pct_mapped = pd.to_numeric(samples_dataframe['archs4_pct_mapped'], errors='coerce')

	is_missing = ~in_archs4
	is_low_mapped = pct_mapped.isna() | (pct_mapped < min_archs4_pct_mapped)

	flagged_samples = []
	for gsm, missing, low, pct in zip(samples_dataframe['geo_accession'], is_missing, is_low_mapped, pct_mapped):
		if not (missing or low or gsm in manual_reasons):
			continue
		reason = 'missing_from_archs4' if missing else ('pct_mapped_nan' if pd.isna(pct) else 'low_pct_mapped')
		if gsm in manual_reasons and not (missing or low):
			reason = 'manual: ' + manual_reasons[gsm]
		flagged_samples.append({
			'geo_accession': gsm,
			'reason': reason,
			'archs4_pct_mapped': None if pd.isna(pct) else float(pct),
		})

	result = {
		'series_key': series_key,
		'needs_reprocessing': len(flagged_samples) > 0,
		'flagged_samples': flagged_samples,
		'generatedAt': datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%S.%fZ'),
	}

	# Write
	with open(f'{outfile}.tmp', 'w') as f:
		json.dump(result, f, indent=2)

	# Export
	os.rename(f'{outfile}.tmp', outfile)
	print(f'[classifySeriesReprocessing] {series_key}: needs_reprocessing={result["needs_reprocessing"]} '
		  f'({len(flagged_samples)} flagged / {len(samples_dataframe)} samples) -> {outfile}')

#############################################
########## 9. GSM to SRR resolution
#############################################

def usedGsms(doc):
	"""
	The GSMs in a series review doc that actually feed at least one
	comparison -- a strict subset of review['groups'], which also carries
	every GSM the manual review merely assigned a group label to, comparison
	or no. extractSeriesCounts (H5 arm) reads the full groups set regardless,
	since a wasted H5 column costs nothing; the FASTQ arm's own steps
	(resolveSeriesSraAccessions, mergeReprocessedSeriesCounts) use this
	narrower set instead, since resolving/downloading/quantifying a sample
	that will never be selected by any comparison is real, avoidable network
	and compute cost -- a GSM whose group is not the perturbation or a
	control of anything is left out entirely.

	Parameters:
	-----------
	doc : dict
		One series' review document (the per-series review file)

	Returns:
	--------
	Sorted list of GSM accessions.
	"""
	referenced_groups = set()
	for comparison in doc['comparisons']:
		referenced_groups.add(comparison['perturbation'])
		referenced_groups.update(comparison['controls'])
	# Each value is the sample's full review metadata (characteristics, group,
	# sourceName, title), not a bare group name -- the group name is nested
	# under its own 'group' key
	return sorted(gsm for gsm, meta in doc['groups'].items() if meta['group'] in referenced_groups)


def resolveSeriesSraAccessions(infiles, outfile, series_key):
	"""
	Resolve one series' GSM -> SRR mapping for the FASTQ reprocessing arm,
	scoped to exactly the GSMs actually referenced by one of this series'
	comparisons (usedGsms) -- a series can have review['groups'] entries with
	no comparison behind them at all (e.g. a reference line profiled but
	never contrasted against anything), and no SRA lookup should be spent on
	those. Only ever called for a series classifySeriesReprocessing flagged
	needs_reprocessing (the job generator's own gate); a clean series never
	needs a FASTQ path at all.

	A GSM that cannot be resolved (no matching SRA experiment, or an
	experiment with no runs) is recorded as unresolved rather than failing the
	whole series -- one stubborn GSM should not block reprocessing everything
	else an already-flagged series needs.

	Parameters:
	-----------
	infiles : tuple
		This series' review JSON and its reprocessing classification JSON
	outfile : str
		Path to this series' GSM -> SRR mapping JSON
	series_key : str
		The review's hyphen-joined series key
	"""
	# Split infiles
	review_file         = [x for x in infiles if isSeriesReviewFile(x)][0]
	classification_file = [x for x in infiles if x.endswith('-classification.json')][0]

	# Read the review, scoped to exactly this series' comparison-referenced GSMs
	gsms = usedGsms(readSeriesReview(review_file))

	resolved_map = fetchSraRunAccessions(gsms)

	samples = []
	unresolved_samples = []
	for gsm in gsms:
		entry = resolved_map.get(gsm)
		if entry is None:
			unresolved_samples.append({'geo_accession': gsm, 'reason': 'not_found_in_sra'})
			continue
		if not entry['srrs']:
			unresolved_samples.append({'geo_accession': gsm, 'reason': 'no_runs_found'})
			continue
		samples.append({
			'geo_accession': gsm,
			'srrs': entry['srrs'],
			'library_layout': entry['library_layout'],
			'instrument_model': entry['instrument_model'],
		})

	result = {
		'series_key': series_key,
		'nr_samples': len(gsms),
		'nr_resolved': len(samples),
		'samples': samples,
		'unresolved_samples': unresolved_samples,
		'generatedAt': datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%S.%fZ'),
	}

	# Write
	with open(f'{outfile}.tmp', 'w') as f:
		json.dump(result, f, indent=2)

	# Export
	os.rename(f'{outfile}.tmp', outfile)
	print(f'[resolveSeriesSraAccessions] {series_key}: {len(samples)}/{len(gsms)} GSMs resolved'
		  + (f', {len(unresolved_samples)} unresolved' if unresolved_samples else '') + f' -> {outfile}')

#############################################
########## 10. FASTQ quantification
#############################################

def buildTranscriptGeneMap(reference_fastas):
	"""
	Map every transcript in the kallisto reference to its (unversioned)
	Ensembl gene, parsed straight from the reference FASTA headers used to
	build the index rather than a live Biomart call -- archs4py's own
	gene-level aggregation calls a Biomart archive server that returned a 500
	mid-run in sandbox049-archs4_sample_rescue's own testing; every field this
	needs is already sitting in the same FASTA the index was built from, e.g.
	">ENST00000631435.1 cdna ... gene:ENSG00000282253.1 ...". Version suffixes
	are stripped from both ids so they match ARCHS4's own unversioned gene_id
	convention (data/archs4-census/s01-archs.dir/02-metadata/archs4-gene_annotations.tsv).

	Parameters:
	-----------
	reference_fastas : list
		The cDNA and ncRNA FASTA files the kallisto index was built from

	Returns:
	--------
	Dict mapping unversioned transcript id to unversioned gene id.
	"""
	header_pattern = re.compile(r'^>(\S+)\s.*gene:(\S+)')
	transcript_to_gene = {}
	for fasta_file in reference_fastas:
		with gzip.open(fasta_file, 'rt') as f:
			for line in f:
				if not line.startswith('>'):
					continue
				match = header_pattern.match(line)
				if match:
					transcript_id = match.group(1).split('.')[0]
					gene_id = match.group(2).split('.')[0]
					transcript_to_gene[transcript_id] = gene_id
	return transcript_to_gene


def downloadSraRuns(srr_list, fastq_dir, fasterq_dump_bin):
	"""
	Download every run in srr_list into fastq_dir with fasterq-dump, called
	directly rather than through archs4py/xalign's own load() wrapper --
	that wrapper already takes its own output directory per call (unlike the
	kallisto step, it has no shared-path hazard), but going direct keeps both
	download and quantification on the same explicit code path instead of
	half reusing the package.

	--temp is passed explicitly and scoped under fastq_dir: fasterq-dump
	otherwise defaults its scratch directory to the process's current working
	directory, which for a SLURM job is the pipeline repo root rather than
	this per-sample directory -- a cancelled or failed job then leaves large
	fasterq.tmp.<host>.<pid> directories behind at the repo root instead of
	inside the fastq_dir that gets cleaned up on success.

	Parameters:
	-----------
	srr_list : list
		SRA run accessions to download
	fastq_dir : str
		Directory fasterq-dump writes into
	fasterq_dump_bin : str
		Path to the fasterq-dump binary

	Returns:
	--------
	bool, True if every run downloaded is paired-end (mate 1/2 files),
	False if single-end. Mixed layout across runs of the same GSM is not
	expected and is not checked for beyond the first run.
	"""
	os.makedirs(fastq_dir, exist_ok=True)
	temp_dir = os.path.join(fastq_dir, 'tmp')
	os.makedirs(temp_dir, exist_ok=True)
	for srr in srr_list:
		cmd = [fasterq_dump_bin, '-f', '--mem', '2G', '--split-3', '--threads', '2',
			   '--skip-technical', '--temp', temp_dir, '-O', fastq_dir, srr]
		result = subprocess.run(cmd, capture_output=True, text=True)
		if result.returncode != 0:
			raise RuntimeError(f'[downloadSraRuns] {srr}: fasterq-dump failed (exit {result.returncode}): {result.stderr[-2000:]}')

	is_paired = os.path.exists(os.path.join(fastq_dir, f'{srr_list[0]}_1.fastq'))
	for srr in srr_list:
		expected = [f'{srr}_1.fastq', f'{srr}_2.fastq'] if is_paired else [f'{srr}.fastq']
		for name in expected:
			path = os.path.join(fastq_dir, name)
			if not os.path.exists(path) or os.path.getsize(path) == 0:
				raise RuntimeError(f'[downloadSraRuns] {srr}: missing or empty {path} after download')
	return is_paired


def concatenateSraRuns(srr_list, fastq_dir, is_paired):
	"""
	Merge multiple runs of the same GSM into one file per mate, so kallisto
	sees one library rather than being run once per run and summed --
	matching how ARCHS4's own pipeline treats multi-run GSMs. A single-run
	GSM is returned as-is, with nothing to concatenate.

	Parameters:
	-----------
	srr_list : list
		SRA run accessions already downloaded into fastq_dir
	fastq_dir : str
		Directory holding the downloaded run files
	is_paired : bool
		Whether the runs are paired-end

	Returns:
	--------
	List of one (single-end) or two (paired-end) fastq file paths.
	"""
	if len(srr_list) == 1:
		srr = srr_list[0]
		if is_paired:
			return [os.path.join(fastq_dir, f'{srr}_1.fastq'), os.path.join(fastq_dir, f'{srr}_2.fastq')]
		return [os.path.join(fastq_dir, f'{srr}.fastq')]

	mate_suffixes = ['_1.fastq', '_2.fastq'] if is_paired else ['.fastq']
	merged_files = []
	for suffix in mate_suffixes:
		merged_file = os.path.join(fastq_dir, f'merged{suffix}')
		with open(merged_file, 'wb') as out_handle:
			for srr in srr_list:
				with open(os.path.join(fastq_dir, f'{srr}{suffix}'), 'rb') as in_handle:
					shutil.copyfileobj(in_handle, out_handle)
		merged_files.append(merged_file)
	return merged_files


def runKallistoQuant(fastq_files, is_paired, kallisto_dir, kallisto_bin, kallisto_index):
	"""
	Run kallisto quant directly against the fastq file(s), writing into this
	job's own kallisto_dir rather than the fixed shared directory archs4py/
	xalign's align_fastq() hardcodes -- see the module-level comment above
	KALLISTO_THREADS for why that matters once many per-sample jobs run at once.
	-l 200 -s 20 (fragment length mean/sd) are required by kallisto for
	single-end mode, where they cannot be estimated from the reads
	themselves; taken from xalign's own single-end invocation.

	Parameters:
	-----------
	fastq_files : list
		One (single-end) or two (paired-end) fastq file paths
	is_paired : bool
		Whether fastq_files is a paired-end pair
	kallisto_dir : str
		Directory kallisto writes abundance.tsv/run_info.json into
	kallisto_bin : str
		Path to the kallisto binary
	kallisto_index : str
		Path to the kallisto index

	Returns:
	--------
	pandas.DataFrame, kallisto's own abundance.tsv (est_counts per transcript)
	"""
	os.makedirs(kallisto_dir, exist_ok=True)
	cmd = [kallisto_bin, 'quant', '-i', kallisto_index, '-t', str(KALLISTO_THREADS), '-o', kallisto_dir]
	if is_paired:
		cmd += fastq_files
	else:
		cmd += ['--single', '-l', '200', '-s', '20'] + fastq_files
	result = subprocess.run(cmd, capture_output=True, text=True)
	if result.returncode != 0:
		raise RuntimeError(f'[runKallistoQuant] kallisto exited {result.returncode}: {result.stderr[-2000:]}')
	return pd.read_csv(os.path.join(kallisto_dir, 'abundance.tsv'), sep='\t')


def reprocessSampleFastq(infiles, outfile, gsm):
	"""
	Download one GSM's FASTQ file(s), quantify with kallisto against the same
	reference ARCHS4 itself used, aggregate to gene level locally from the
	reference FASTA's own headers, reindex to ARCHS4's own gene set, then
	delete the FASTQ once the gene-level output is confirmed written -- the
	FASTQ arm's per-sample counterpart to extractSeriesCounts' H5 read. The
	kallisto working files (abundance.tsv, run_info.json) are left behind
	next to outfile; only the FASTQ, the large and re-downloadable part, is
	deleted.

	Parameters:
	-----------
	infiles : tuple
		This series' GSM -> SRR mapping JSON (resolveSeriesSraAccessions), the
		ARCHS4 gene annotation TSV, and the kallisto binary, index and
		reference FASTAs and fasterq-dump binary from xalign_data_dir
	outfile : str
		Path to this sample's single-column gene counts TSV
	gsm : str
		The GEO sample accession to reprocess
	"""
	# Split infiles
	resolution_file = [x for x in infiles if x.endswith('-gsm_to_srr.json')][0]
	gene_file       = [x for x in infiles if 'gene_annotations' in x][0]
	kallisto_bin     = [x for x in infiles if os.path.basename(x) == 'kallisto'][0]
	kallisto_index   = [x for x in infiles if x.endswith('.idx')][0]
	reference_fastas = [x for x in infiles if x.endswith('.fastq.gz')]
	fasterq_dump_bin = [x for x in infiles if os.path.basename(x).startswith('fasterq-dump')][0]

	# Read this GSM's resolved SRR list and layout
	with open(resolution_file) as openfile:
		resolution = json.load(openfile)
	sample = next((s for s in resolution['samples'] if s['geo_accession'] == gsm), None)
	if sample is None:
		raise ValueError(f'[reprocessSampleFastq] {gsm}: not among the resolved samples in {resolution_file}')
	srr_list = sample['srrs']

	# Download, then merge multi-run GSMs into one file per mate
	out_dir   = os.path.dirname(outfile)
	fastq_dir = os.path.join(out_dir, 'fastq')
	is_paired = downloadSraRuns(srr_list, fastq_dir, fasterq_dump_bin)
	fastq_files = concatenateSraRuns(srr_list, fastq_dir, is_paired)

	# Quantify, then aggregate transcript-level counts to gene level
	kallisto_dir = os.path.join(out_dir, 'kallisto')
	abundance_dataframe = runKallistoQuant(fastq_files, is_paired, kallisto_dir, kallisto_bin, kallisto_index)
	transcript_to_gene = buildTranscriptGeneMap(reference_fastas)
	abundance_dataframe['gene_id'] = abundance_dataframe['target_id'].str.split('.').str[0].map(transcript_to_gene)
	gene_counts = abundance_dataframe.dropna(subset=['gene_id']).groupby('gene_id')['est_counts'].sum()

	# Reindex to ARCHS4's own gene set, so this sample's output lines up
	# gene-for-gene with the H5 arm's -- a gene the index has no transcripts
	# for, or that this sample had zero reads for, reads as 0 rather than
	# being absent
	gene_dataframe = pd.read_csv(gene_file, sep='\t', keep_default_na=False, na_values=[])
	result_dataframe = pd.DataFrame({'gene_id': gene_dataframe['gene_id']})
	result_dataframe[gsm] = result_dataframe['gene_id'].map(gene_counts).fillna(0).round().astype(np.uint32)

	# Write. Compression is named rather than inferred, since the temporary
	# name ends in .tmp and pandas would otherwise write it out uncompressed
	result_dataframe.to_csv(f'{outfile}.tmp', sep='\t', index=False, compression='gzip')

	# Export, then delete the FASTQ only once the gene-level output is
	# confirmed written -- a failure before this point leaves the FASTQ
	# behind for the next attempt to reuse rather than re-download
	os.rename(f'{outfile}.tmp', outfile)
	shutil.rmtree(fastq_dir, ignore_errors=True)
	print(f'[reprocessSampleFastq] {gsm}: {len(srr_list)} run(s), '
		  f'{int(result_dataframe[gsm].sum()):,} total counts across {len(result_dataframe):,} genes -> {outfile}')

#############################################
########## 11. FASTQ arm series merge
#############################################

def mergeReprocessedSeriesCounts(infiles, outfile, series_key):
	"""
	Combine one flagged series' per-sample FASTQ-arm counts
	(reprocessSampleFastq) into a single gene x sample matrix, in the same
	schema extractSeriesCounts produces on the H5 side -- gene_id plus one
	column per GSM -- so runDeseq2 never needs to know which arm produced a
	series' counts. Columns are exactly usedGsms(doc), the same
	comparison-referenced subset resolveSeriesSraAccessions resolved and
	reprocessSampleFastq produced output for -- not the full review['groups'],
	which can carry GSMs no comparison ever selects. Only ever called once
	every one of those GSMs already has its own per-sample output; the job
	generator's own gate is what enforces that, so this never partially
	merges a series still waiting on one more sample.

	Every per-sample file was already reindexed to ARCHS4's own gene set by
	reprocessSampleFastq, so columns are joined positionally rather than
	merged on gene_id -- cheaper, and the alignment is checked explicitly
	rather than assumed.

	Parameters:
	-----------
	infiles : tuple
		This series' review JSON and every one of its per-sample counts
		files (02-reprocessed/{series_key}/samples/{gsm}/...)
	outfile : str
		Path to this series' merged gzipped counts TSV
	series_key : str
		The review's hyphen-joined series key
	"""
	# Split infiles
	review_file = [x for x in infiles if isSeriesReviewFile(x)][0]
	map_file = [x for x in infiles if 'canonical_gene_map' in x][0]
	sample_files = [x for x in infiles if x.endswith('-counts.tsv.gz')]

	# Read the review, scoped to exactly this series' comparison-referenced GSMs
	gsms = usedGsms(readSeriesReview(review_file))

	sample_file_by_gsm = {}
	for gsm in gsms:
		matches = [x for x in sample_files if f'/{gsm}/' in x]
		if not matches:
			raise ValueError(f'[mergeReprocessedSeriesCounts] {series_key}: no per-sample file passed in for {gsm}')
		sample_file_by_gsm[gsm] = matches[0]

	# Build column by column, checking every file's gene_id axis lines up
	# with the first before trusting a positional join
	result_dataframe = None
	for gsm in gsms:
		sample_dataframe = pd.read_csv(sample_file_by_gsm[gsm], sep='\t', dtype={'gene_id': str})
		if result_dataframe is None:
			result_dataframe = sample_dataframe[['gene_id']].copy()
		elif not (sample_dataframe['gene_id'].values == result_dataframe['gene_id'].values).all():
			raise ValueError(f'[mergeReprocessedSeriesCounts] {series_key}: {gsm} gene_id axis does not match the rest of the series')
		result_dataframe[gsm] = sample_dataframe[gsm]

	# Collapse alternate-haplotype and patch loci onto their primary gene_id,
	# here rather than per sample so no per-sample FASTQ output needs redoing
	map_dataframe = pd.read_csv(map_file, sep='\t', keep_default_na=False, na_values=[], usecols=['gene_id', 'canonical_gene_id'])
	result_dataframe = collapseAlternateLoci(result_dataframe, map_dataframe)

	# Write. Compression is named rather than inferred, since the temporary
	# name ends in .tmp and pandas would otherwise write it out uncompressed
	result_dataframe.to_csv(f'{outfile}.tmp', sep='\t', index=False, compression='gzip')

	# Export
	os.rename(f'{outfile}.tmp', outfile)
	writeStamp(outfile, countsStamp(gsms))
	print(f'[mergeReprocessedSeriesCounts] {series_key}: {len(gsms)} samples, {len(result_dataframe):,} genes -> {outfile}')

#######################################################
#######################################################
########## S2. Differential expression
#######################################################
#######################################################

#############################################
########## 1. Table helpers
#############################################

def writeIfChanged(dataframe, path):

	# Rewrite a TSV only when its content changes, so a rebuild leaves the timestamp of
	# an unchanged sample table alone and does not send finished comparisons back through
	# the pipeline
	text = dataframe.to_csv(sep='\t', index=False)
	if os.path.exists(path):
		with open(path) as openfile:
			if openfile.read() == text:
				return
	with open(f'{path}.tmp', 'w') as openfile:
		openfile.write(text)
	os.rename(f'{path}.tmp', path)

#############################################
########## 2. GSEA summary
#############################################
# The gene sets carried into the summary: a short name for the column prefix, the
# collection the term sits in inside each comparison's GSEA table, and the term's ID.
gsea_summary_sets = [
	('DE-4.1',                         'DE-hotspot_submodules_20260624', 'DE-4.1'),
	('endoderm_development',           'GO_Biological_Process_2026',     'Endoderm Development (GO:0007492)'),
	('chemical_synaptic_transmission', 'GO_Biological_Process_2026',     'Chemical Synaptic Transmission (GO:0007268)'),
	('nervous_system_development',     'GO_Biological_Process_2026',     'Nervous System Development (GO:0007399)'),
	('bhattacharya_esc',               'MSigDB_C2_Bhattacharya',         'BHATTACHARYA_EMBRYONIC_STEM_CELL')
]
gsea_summary_columns = ['setSize', 'NES', 'pvalue', 'p.adjust']

def summariseGsea(infiles, outfile):
	"""
	Collect the GSEA result of a few gene sets across every comparison into one table.

	A set that a comparison did not test, because it kept fewer than the minimum
	number of genes among the ranked ones, is left empty, so an empty cell means "not
	tested" and never "not significant".

	Parameters:
	-----------
	infiles : tuple
		The comparison manifest, and every comparison's GSEA table
	outfile : str
		Path to the wide summary TSV, with one row per comparison. A long version,
		with one row per comparison and tested gene set, is written beside it first.
	"""
	# Split infiles
	manifest_file = [x for x in infiles if x.endswith('comparison_manifest.tsv')][0]
	gsea_files = {re.sub(r'^archs4-(.*)-gsea\.tsv$', r'\1', os.path.basename(x)): x for x in infiles if x.endswith('-gsea.tsv')}

	# Read
	manifest_dataframe = pd.read_csv(manifest_file, sep='\t', keep_default_na=False, na_values=[])
	missing = [x for x in manifest_dataframe['comparison_id'] if x not in gsea_files]
	if missing:
		raise ValueError(f'[summariseGsea] {len(missing)} comparisons have no GSEA table, e.g. {missing[:3]}')

	wide_rows = []
	long_rows = []
	for row in manifest_dataframe.sort_values('comparison_id').itertuples():
		gsea_dataframe = pd.read_csv(gsea_files[row.comparison_id], sep='\t')
		record = {
			'comparison_id'  : row.comparison_id,
			'series'         : row.series,
			'perturbation'   : row.perturbation,
			'controls'       : row.controls,
			'nr_perturbation': row.nr_perturbation,
			'nr_control'     : row.nr_control,
			'reanalysis'     : row.reanalysis
		}
		for name, collection, term in gsea_summary_sets:
			hit = gsea_dataframe[(gsea_dataframe['collection'] == collection) & (gsea_dataframe['ID'] == term)]
			if len(hit) > 1:
				raise ValueError(f'[summariseGsea] {row.comparison_id}: {term!r} appears {len(hit)} times in {collection}')
			for column in gsea_summary_columns:
				record[f'{name}_{column}'] = hit[column].iloc[0] if len(hit) else np.nan
			if len(hit):
				long_rows.append({'comparison_id': row.comparison_id, 'series': row.series, 'gene_set': name, 'collection': collection, 'term': term,
								  **{column: hit[column].iloc[0] for column in gsea_summary_columns}})
		wide_rows.append(record)

	# Write the long table first, so the wide table's presence means both were written
	long_dataframe = pd.DataFrame(long_rows)
	writeIfChanged(long_dataframe, outfile.replace('.tsv', '_long.tsv'))
	wide_dataframe = pd.DataFrame(wide_rows)
	writeIfChanged(wide_dataframe, outfile)
	tested = ', '.join([f'{name} {int(wide_dataframe[f"{name}_NES"].notna().sum())}' for name, collection, term in gsea_summary_sets])
	print(f'[summariseGsea] {len(wide_dataframe)} comparisons; tested per gene set: {tested} -> {outfile}')

#############################################
########## 3. GSEA merged summary
#############################################
# The gene sets kept in the merged table: MSigDB's pluripotency collection in full, GO:BP's
# ecto-/meso-/endoderm formation and development terms, the matching WikiPathways
# ecto-/meso-/endoderm terms plot_gsea_bridge's bridge plots use (so this table and the
# bridge plots agree on at least one germ-layer source), GO:BP's nervous system development,
# and DE-4.1 (the hotspot module this pipeline is built around). Every other tested gene set
# is dropped -- the point is a small, comparable cross-corpus table, not a full GSEA dump.
#
# run_gsea reads GO:BP/WikiPathways from Enrichr-style files (GENESET_DIR in
# archs4-census.R), not msigdbr, so term IDs here are that file's own naming
# ("Endoderm Development (GO:0007492)", "Mesodermal Commitment Pathway WP2857"), not
# msigdbr's ("GOBP_...", "WP_..."). Two casualties of that file not being msigdbr:
# - No "mesendoderm development" term exists in this GO:BP file at all (msigdbr's
#   GOBP_MESENDODERM_DEVELOPMENT has no Enrichr equivalent), so that row is dropped.
# - Plain "Nervous System Development (GO:0007399)" *is* in this file (msigdbr excludes it
#   as too large/generic), so it replaces the 3 next-most-specific substitutes used while
#   nervous-system-development terms were msigdbr-sourced.
GSEA_MERGE_SETS = [
	('MSigDB_C2_Pluripotency',         'BHATTACHARYA_EMBRYONIC_STEM_CELL'),
	('MSigDB_C2_Pluripotency',         'WONG_EMBRYONIC_STEM_CELL_CORE'),
	('MSigDB_C2_Pluripotency',         'MUELLER_PLURINET'),
	('GO_Biological_Process',          'Ectoderm Development (GO:0007398)'),
	('GO_Biological_Process',          'Mesoderm Development (GO:0007498)'),
	('GO_Biological_Process',          'Endoderm Development (GO:0007492)'),
	('GO_Biological_Process',          'Endoderm Formation (GO:0001706)'),
	('WikiPathways',                   'Ectoderm Differentiation WP2858'),
	('WikiPathways',                   'Mesodermal Commitment Pathway WP2857'),
	('WikiPathways',                   'Endoderm Differentiation WP2853'),
	('GO_Biological_Process',          'Nervous System Development (GO:0007399)'),
	('DE-hotspot_submodules_20260624', 'DE-4.1'),
]

def mergeGseaResults(infiles, outfile):
	"""
	Collect a fixed shortlist of gene sets (GSEA_MERGE_SETS) out of every comparison's
	GSEA table into one long-format file, comparison_id-tagged.

	A gene set a comparison did not test (kept fewer than GSEA_MIN_SIZE ranked genes among
	its measured genes) is simply absent from that comparison's rows here, not filled in as
	a blank row -- same "missing means not tested" convention summariseGsea uses.

	Parameters:
	-----------
	infiles : list
		Every comparison's own archs4-<comparison_id>-gsea.tsv
	outfile : str
		Path to the merged long-format TSV, one row per (comparison_id, gene set) pair
		that was actually tested and is in GSEA_MERGE_SETS.
	"""
	gsea_files = [x for x in infiles if x.endswith('-gsea.tsv')]
	wanted_dataframe = pd.DataFrame(GSEA_MERGE_SETS, columns=['collection', 'ID'])

	row_frames = []
	for f in gsea_files:
		comparison_id = re.sub(r'^archs4-(.*)-gsea\.tsv$', r'\1', os.path.basename(f))
		gsea_dataframe = pd.read_csv(f, sep='\t')
		hit_dataframe = gsea_dataframe.merge(wanted_dataframe, on=['collection', 'ID'], how='inner')
		hit_dataframe.insert(0, 'comparison_id', comparison_id)
		row_frames.append(hit_dataframe)

	merged_dataframe = pd.concat(row_frames, ignore_index=True) if row_frames else pd.DataFrame(columns=['comparison_id'] + list(wanted_dataframe.columns))
	merged_dataframe = merged_dataframe.sort_values(['comparison_id', 'collection', 'ID']).reset_index(drop=True)

	# Write
	writeIfChanged(merged_dataframe, outfile)

	tested = merged_dataframe.groupby('ID')['comparison_id'].nunique().reindex([x[1] for x in GSEA_MERGE_SETS], fill_value=0)
	summary_text = ', '.join(f'{term} {int(n)}/{len(gsea_files)}' for term, n in tested.items())
	print(f'[mergeGseaResults] {len(gsea_files)} comparisons, {len(GSEA_MERGE_SETS)} gene sets requested; {summary_text} -> {outfile}')

#############################################
########## 4. Lineage GSEA merged summary
#############################################

# Naive and primed hPSC gene sets from the in-house 4CL (KLF17+ naive) vs E8 (primed) DESeq2:
# protein-coding genes only (repeats/TEs and non-coding dropped), padj < 0.05 and baseMean >= 50,
# the 85 most up in 4CL (Naive_4CL) and the 85 most up in E8 (Primed_E8) by log2 fold change.
# Two filters keep the sets about pluripotency state rather than detection or culture medium:
# a gene must be ranked (non-missing shrunken log2 fold change) in at least 80% of the primed
# loss-of-function comparisons, since naive-only genes that are off in primed hPSCs never enter a
# ranking; and FGF/ERK response genes are dropped, since E8 carries FGF2 and 4CL inhibits MEK.
# Genes in any lineage_stage_v18 set are also left out (e.g. CER1, LEFTY2 in Definitive_endoderm;
# FEZF1, LHX4 in Neuroectoderm), so a naive/primed call never shares genes with a lineage call.
# 85 genes matches the lineage_stage_v18 sets. Long format as the other lineage gene set files.
naive_primed_set_size = 85
naive_primed_min_basemean = 50
naive_primed_min_ranked_fraction = 0.8
erk_response_genes = ['DUSP4', 'DUSP5', 'DUSP6', 'SPRY1', 'SPRY2', 'SPRY4', 'SPRED1', 'SPRED2', 'SPRED3', 'ETV1', 'ETV4', 'ETV5',
					  'EGR1', 'EGR2', 'EGR3', 'FOS', 'FOSB', 'FOSL1', 'IER3', 'PHLDA1', 'MYC']

def buildNaivePrimedGenesets(infiles, outfile):

	# Split infiles
	naive_primed_file = [x for x in infiles if x.endswith('-reverse-deseq.tsv')][0]
	comparison_file = [x for x in infiles if x.endswith('primed_lof_comparisons.tsv')][0]
	comparison_ids = set(pd.read_csv(comparison_file, sep='\t')['comparison_id'])
	lineage_file = [x for x in infiles if x.endswith('lineage_stage_v18-gene_sets.tsv')][0]
	lineage_gene_ids = set(pd.read_csv(lineage_file, sep='\t')['gene_id'])
	deseq_files = [x for x in infiles if x.endswith('-deseq2.tsv') and re.sub(r'^archs4-(.*)-deseq2\.tsv$', r'\1', os.path.basename(x)) in comparison_ids]

	# Fraction of primed loss-of-function comparisons that rank each gene
	ranked_counts = {}
	for f in deseq_files:
		for gene_id in pd.read_csv(f, sep='\t', usecols=['gene_id', 'lfcShrunk']).dropna()['gene_id'].unique():
			ranked_counts[gene_id] = ranked_counts.get(gene_id, 0) + 1
	ranked_fraction = pd.Series(ranked_counts) / len(deseq_files)

	# Read; drop repeats/TEs, non-coding genes, rarely ranked genes and FGF/ERK response genes
	deseq_dataframe = pd.read_csv(naive_primed_file, sep='\t')
	deseq_dataframe = deseq_dataframe[(deseq_dataframe['gene_biotype'] == 'protein_coding') & deseq_dataframe['gene_id'].str.startswith('ENSG')]
	deseq_dataframe = deseq_dataframe[(deseq_dataframe['padj'] < 0.05) & (deseq_dataframe['baseMean'] >= naive_primed_min_basemean)].drop_duplicates('gene_name')
	nr_passing = len(deseq_dataframe)
	deseq_dataframe = deseq_dataframe[deseq_dataframe['gene_id'].map(ranked_fraction).fillna(0) >= naive_primed_min_ranked_fraction]
	deseq_dataframe = deseq_dataframe[~deseq_dataframe['gene_name'].isin(erk_response_genes) & ~deseq_dataframe['gene_id'].isin(lineage_gene_ids)]

	# Take the most up in each condition
	set_frames = []
	for set_name, ascending in [('Naive_4CL', False), ('Primed_E8', True)]:
		set_dataframe = deseq_dataframe[(deseq_dataframe['log2FoldChange'] < 0) if ascending else (deseq_dataframe['log2FoldChange'] > 0)].sort_values('log2FoldChange', ascending=ascending).head(naive_primed_set_size)
		set_frames.append(pd.DataFrame({'set_name': set_name, 'N': naive_primed_set_size, 'gene': set_dataframe['gene_name'].values, 'gene_id': set_dataframe['gene_id'].values,
										'rank': range(1, len(set_dataframe) + 1), 'score': set_dataframe['log2FoldChange'].round(3).values}))
	result_dataframe = pd.concat(set_frames, ignore_index=True)

	# Write
	os.makedirs(os.path.dirname(outfile), exist_ok=True)
	result_dataframe.to_csv(outfile, sep='\t', index=False)
	print(f'[buildNaivePrimedGenesets] {nr_passing} protein-coding genes passing padj/baseMean, {len(deseq_dataframe)} also ranked in >= {naive_primed_min_ranked_fraction:.0%} of {len(deseq_files)} comparisons and not FGF/ERK response or v18 genes; '
		  + ', '.join(f'{x} {int((result_dataframe.set_name == x).sum())}' for x in result_dataframe.set_name.unique()) + f' -> {outfile}')

def mergeLineageGseaResults(infiles, outfile):

	# Read every comparison's lineage GSEA table, tagged with its comparison_id
	lineage_files = [x for x in infiles if x.endswith('-lineage_gsea.tsv')]
	row_frames = []
	for f in lineage_files:
		comparison_id = re.sub(r'^archs4-(.*)-lineage_gsea\.tsv$', r'\1', os.path.basename(f))
		lineage_dataframe = pd.read_csv(f, sep='\t')
		lineage_dataframe.insert(0, 'comparison_id', comparison_id)
		row_frames.append(lineage_dataframe)
	merged_dataframe = pd.concat(row_frames, ignore_index=True).sort_values(['comparison_id', 'collection', 'ID']).reset_index(drop=True)

	# Export comparison x gene set NES table, gene sets named collection:set
	wide_dataframe = merged_dataframe.assign(gene_set=merged_dataframe['collection'] + ':' + merged_dataframe['ID']).pivot(index='comparison_id', columns='gene_set', values='NES').reset_index()
	writeIfChanged(wide_dataframe, outfile.replace('_merged.tsv', '_nes_wide.tsv'))

	# Write
	writeIfChanged(merged_dataframe, outfile)

	nr_tested = merged_dataframe['NES'].notna().sum()
	print(f'[mergeLineageGseaResults] {len(lineage_files)} comparisons, {merged_dataframe["ID"].nunique()} lineage sets; {nr_tested}/{len(merged_dataframe)} (comparison, set) pairs tested -> {outfile}')

#############################################
########## 5. GSEA rank-biserial merged summary
#############################################

def mergeGseaRankBiserialResults(infiles, outfile):

	# Read every comparison's rank-biserial table, kept to the GSEA_MERGE_SETS shortlist and
	# tagged with its comparison_id. An untested set is absent, as in mergeGseaResults
	rb_files = [x for x in infiles if x.endswith('-gsea_rank_biserial.tsv')]
	wanted_dataframe = pd.DataFrame(GSEA_MERGE_SETS, columns=['collection', 'ID'])
	row_frames = []
	for f in rb_files:
		comparison_id = re.sub(r'^archs4-(.*)-gsea_rank_biserial\.tsv$', r'\1', os.path.basename(f))
		rb_dataframe = pd.read_csv(f, sep='\t').merge(wanted_dataframe, on=['collection', 'ID'], how='inner')
		rb_dataframe.insert(0, 'comparison_id', comparison_id)
		row_frames.append(rb_dataframe)
	merged_dataframe = pd.concat(row_frames, ignore_index=True).sort_values(['comparison_id', 'collection', 'ID']).reset_index(drop=True)

	# Export comparison x gene set rank-biserial table, gene sets named collection:set
	wide_dataframe = merged_dataframe.assign(gene_set=merged_dataframe['collection'] + ':' + merged_dataframe['ID']).pivot(index='comparison_id', columns='gene_set', values='rb_vs_all').reset_index()
	writeIfChanged(wide_dataframe, outfile.replace('_merged.tsv', '_wide.tsv'))

	# Write
	writeIfChanged(merged_dataframe, outfile)

	tested = merged_dataframe.groupby('ID')['comparison_id'].nunique().reindex([x[1] for x in GSEA_MERGE_SETS], fill_value=0)
	summary_text = ', '.join(f'{term} {int(n)}/{len(rb_files)}' for term, n in tested.items())
	print(f'[mergeGseaRankBiserialResults] {len(rb_files)} comparisons, {len(GSEA_MERGE_SETS)} gene sets requested; {summary_text} -> {outfile}')

#######################################################
#######################################################
########## S4. Cross-comparison structure
#######################################################
#######################################################

#############################################
########## 1. Pairwise correlations
#############################################

def buildLfcMatrix(infiles):
	"""
	Build the genes x comparisons matrix of shrunken log2 fold changes,
	restricted to genes with a real (non-NA) lfcShrunk in every comparison.

	Independent filtering drops a different low-count gene set per
	comparison, so a gene missing from even one comparison's table is
	dropped from all of them -- a partly-missing row would either break a
	downstream correlation/PCA or force silently inventing a fold change no
	comparison actually measured. Shared by calculateComparisonCorrelations
	and the PCA stage, so both operate on exactly the same gene set.

	Parameters:
	-----------
	infiles : list
		Every comparison's own archs4-<comparison_id>-deseq2.tsv (any other
		paths in the list, e.g. the review JSON, are ignored)

	Returns:
	--------
	pandas.DataFrame, genes (index, gene_id) x comparisons (columns), no NAs.
	"""
	deseq_files = [x for x in infiles if x.endswith('-deseq2.tsv')]
	columns = {}
	for f in deseq_files:
		comparison_id = re.sub(r'^archs4-(.*)-deseq2\.tsv$', r'\1', os.path.basename(f))
		series = pd.read_csv(f, sep='\t', usecols=['gene_id', 'lfcShrunk'], index_col='gene_id')['lfcShrunk']
		columns[comparison_id] = series
	lfc_dataframe = pd.DataFrame(columns)
	return lfc_dataframe.dropna(axis=0, how='any')

def calculateComparisonCorrelations(infiles, outfile):
	"""
	Pairwise Spearman correlation between every pair of comparisons' shrunken
	log2 fold changes, over the genes tested (non-NA) in every comparison
	(buildLfcMatrix) -- not each comparison's own top-variable-gene subset,
	so every pair's correlation is computed over the identical gene set as
	every other pair's, not a different pairwise-complete one each time.

	Parameters:
	-----------
	infiles : list
		Every comparison's own archs4-<comparison_id>-deseq2.tsv, plus the
		review JSON (unused here, just along for the ruffus dependency)
	outfile : str
		Path to the wide comparison x comparison correlation matrix
		(diagonal set to 0, since every comparison trivially correlates 1
		with itself, and that guaranteed-true value would otherwise dominate
		attention on a matrix meant to show which *different* comparisons
		resemble each other). The long form -- one row per ordered, non-self
		pair (comparison_a, comparison_b, spearman_r) -- is written beside
		it first, so outfile's own presence means both were written.
	"""
	lfc_dataframe = buildLfcMatrix(infiles)
	if len(lfc_dataframe) < 100:
		raise ValueError(f'[calculateComparisonCorrelations] only {len(lfc_dataframe)} genes are complete across every comparison')

	cor_dataframe = lfc_dataframe.corr(method='spearman')

	# Long form first, every ordered non-self pair -- a self pair is dropped
	# outright here rather than kept at a forced 0, which would misrepresent
	# it as uncorrelated
	long_outfile = outfile.replace('-wide.tsv.gz', '-long.tsv.gz')
	long_dataframe = cor_dataframe.stack().rename('spearman_r').rename_axis(['comparison_a', 'comparison_b']).reset_index()
	long_dataframe = long_dataframe[long_dataframe['comparison_a'] != long_dataframe['comparison_b']]
	long_dataframe.to_csv(f'{long_outfile}.tmp', sep='\t', index=False, compression='gzip')
	os.rename(f'{long_outfile}.tmp', long_outfile)

	# Wide form, diagonal zeroed (see docstring)
	np.fill_diagonal(cor_dataframe.values, 0)
	wide_dataframe = cor_dataframe.reset_index().rename(columns={'index': 'comparison_id'})
	wide_dataframe.to_csv(f'{outfile}.tmp', sep='\t', index=False, compression='gzip')
	os.rename(f'{outfile}.tmp', outfile)

	print(f'[calculateComparisonCorrelations] {len(lfc_dataframe)} genes, {cor_dataframe.shape[0]} comparisons, '
		  f'{len(long_dataframe)} pairs -> {long_outfile}, {outfile}')

#############################################
########## 2. Dimensionality reduction
#############################################
# PCA recipe. Comparisons are the observations, genes the features -- same
# complete-case gene set buildLfcMatrix gives calculateComparisonCorrelations,
# then restricted further to the most variable of those across comparisons,
# same idea (and same constant) as N_HVG in run_series_pca
# (archs4-census.R): a gene whose shrunken LFC barely moves across the
# whole corpus carries no separating signal and would only add noise to the
# component ranking. Centered but not scaled to unit variance -- shrunken
# log2FC already sits on a common, comparable scale across genes, unlike a
# raw count matrix, so scaling would only inflate the influence of genes
# that are noisy rather than informative.
pca_top_var_genes = 2000
pca_n_components = 20

def calculatePca(infiles, outfile):
	"""
	PCA of every comparison's shrunken log2 fold change, comparisons as
	observations and genes as features.

	Parameters:
	-----------
	infiles : list
		Every comparison's own archs4-<comparison_id>-deseq2.tsv, plus the
		review JSON (unused here, just along for the ruffus dependency)
	outfile : str
		Path to the PCA coordinates table (comparison_id, PC1..PCn). The
		gene loadings and variance-explained tables are written beside it
		first, same basename pattern (archs4-pca_loadings.tsv.gz,
		archs4-pca_variance.tsv.gz), so outfile's own presence means all
		three were written.
	"""
	lfc_dataframe = buildLfcMatrix(infiles)
	if len(lfc_dataframe) < 100:
		raise ValueError(f'[calculatePca] only {len(lfc_dataframe)} genes are complete across every comparison')

	# Most variable genes across comparisons. Fewer than pca_top_var_genes
	# surviving the complete-case filter is fine and simply means PCA runs
	# on all of them
	nr_hvg = min(pca_top_var_genes, len(lfc_dataframe))
	hvg_genes = lfc_dataframe.var(axis=1).sort_values(ascending=False).head(nr_hvg).index
	hvg_dataframe = lfc_dataframe.loc[hvg_genes]

	# Run. sklearn's PCA mean-centers internally (and only that -- no
	# scaling), so feature_matrix is passed in as-is
	feature_matrix = hvg_dataframe.T
	nr_pcs = min(pca_n_components, feature_matrix.shape[0] - 1, feature_matrix.shape[1])
	pca = PCA(n_components=nr_pcs)
	scores = pca.fit_transform(feature_matrix.values)
	pc_columns = [f'PC{i + 1}' for i in range(nr_pcs)]

	# Variance-explained table
	variance_outfile = outfile.replace('archs4-pca_coordinates', 'archs4-pca_variance')
	variance_dataframe = pd.DataFrame({
		'pc': pc_columns,
		'standard_deviation': np.sqrt(pca.explained_variance_),
		'variance_explained': pca.explained_variance_ratio_,
		'cumulative_variance_explained': np.cumsum(pca.explained_variance_ratio_),
	})
	variance_dataframe.to_csv(f'{variance_outfile}.tmp', sep='\t', index=False, compression='gzip')
	os.rename(f'{variance_outfile}.tmp', variance_outfile)

	# Gene loadings table -- one row per HVG, one column per PC
	loadings_outfile = outfile.replace('archs4-pca_coordinates', 'archs4-pca_loadings')
	loadings_dataframe = pd.DataFrame(pca.components_.T, index=hvg_dataframe.index, columns=pc_columns)
	loadings_dataframe.index.name = 'gene_id'
	loadings_dataframe = loadings_dataframe.reset_index()
	loadings_dataframe.to_csv(f'{loadings_outfile}.tmp', sep='\t', index=False, compression='gzip')
	os.rename(f'{loadings_outfile}.tmp', loadings_outfile)

	# Coordinates table -- one row per comparison
	coordinates_dataframe = pd.DataFrame(scores, index=feature_matrix.index, columns=pc_columns)
	coordinates_dataframe.index.name = 'comparison_id'
	coordinates_dataframe = coordinates_dataframe.reset_index()
	coordinates_dataframe.to_csv(f'{outfile}.tmp', sep='\t', index=False, compression='gzip')
	os.rename(f'{outfile}.tmp', outfile)

	print(f'[calculatePca] {len(lfc_dataframe)} complete genes, {nr_hvg} HVGs, {feature_matrix.shape[0]} comparisons, '
		  f'{nr_pcs} PCs, PC1 {pca.explained_variance_ratio_[0] * 100:.1f}%, PC2 {pca.explained_variance_ratio_[1] * 100:.1f}% -> {outfile}')

#######################################################
#######################################################
########## Series review files
#######################################################
#######################################################
# One JSON per series key under pipeline/GEO/review (see the README there), the source of
# truth for a series' samples, groups and comparisons. Edited in place, git is the history.
# `samples` is regenerable (refreshSeriesSamples); status, note, triage, groups and
# comparisons are curated.
#
# Outputs record which inputs they were computed from in a sidecar stamp next to them
# (<outfile>.inputs.sha256). Only the fields that change a result go into a stamp -- a
# series' GSM set for counts, a comparison's own perturbation/control GSMs for DESeq2 --
# so editing a note, primed_lof or status never reruns anything. job_scheduler.py skips a job
# whose outfile exists, so a stale output has to be moved away before it reruns: that is
# archiveStaleOutputs, run by hand, dry run by default.

series_review_dir = 'pipeline/GEO/review'
series_review_statuses = ['approved', 'ignored', 'unreviewed']
series_review_key_order = ['series_key', 'schema_version', 'generatedAt', 'migrated_from', 'status', 'note', 'triage', 'samples', 'groups', 'comparisons']

# Names the way counts are built. Bump it when the extraction itself changes (e.g. a new
# gene collapse), so every counts stamp goes stale at once instead of silently matching.
counts_recipe = 'canonical-gene-map-v1'

def isSeriesReviewFile(path):

	# archs4-<key>.json directly inside a directory called review
	return os.path.basename(os.path.dirname(path)) == 'review' and os.path.basename(path).startswith('archs4-') and path.endswith('.json')

def seriesReviewKey(path):

	return os.path.basename(path)[len('archs4-'):-len('.json')]

def readSeriesReview(path):

	with open(path) as openfile:
		return json.load(openfile)

def writeSeriesReview(path, doc):

	# Fixed key order and one-space indent keep git diffs readable; rewrite through a temp file
	ordered = {x: doc[x] for x in series_review_key_order if x in doc}
	ordered.update({x: y for x, y in doc.items() if x not in ordered})
	with open(f'{path}.tmp', 'w') as openfile:
		json.dump(ordered, openfile, indent=1, allow_nan=False)
		openfile.write('\n')
	os.rename(f'{path}.tmp', path)

def hashJson(x):

	return hashlib.sha256(json.dumps(x, sort_keys=True, separators=(',', ':')).encode()).hexdigest()

def comparisonArms(doc, comparison):
	"""
	The perturbation and control GSMs of one comparison, resolved from the series' groups the
	same way run_deseq2 does.

	Returns:
	--------
	Two sorted lists of GSM accessions, perturbation then control.
	"""
	perturbation = sorted(gsm for gsm, meta in doc['groups'].items() if meta['group'] == comparison['perturbation'])
	controls = sorted(gsm for gsm, meta in doc['groups'].items() if meta['group'] in comparison['controls'])
	return perturbation, controls

def countsStamp(gsms):

	return hashJson({'recipe': counts_recipe, 'gsms': sorted(gsms)})

def deseqStamp(doc, comparison):

	perturbation, controls = comparisonArms(doc, comparison)
	return hashJson({'perturbation': perturbation, 'controls': controls})

# Names the sample PCA recipe in archs4-census.R (vst, top 2000 variable genes). Bump it
# when that recipe changes, so every PCA stamp goes stale at once.
pca_recipe = 'vst-hvg2000-v1'

def seriesPcaStamp(doc):

	# The series PCA samples and labels every grouped sample, and marks roles from every comparison
	arms = {x['id']: comparisonArms(doc, x) for x in doc['comparisons']}
	return hashJson({'recipe': pca_recipe, 'groups': {x: y['group'] for x, y in doc['groups'].items()}, 'arms': arms})

def comparisonPcaStamp(doc, comparison):

	perturbation, controls = comparisonArms(doc, comparison)
	return hashJson({'recipe': pca_recipe, 'perturbation': perturbation, 'controls': controls})

def stampPath(outfile):

	return f'{outfile}.inputs.sha256'

def writeStamp(outfile, stamp):

	with open(f'{stampPath(outfile)}.tmp', 'w') as openfile:
		openfile.write(stamp + '\n')
	os.rename(f'{stampPath(outfile)}.tmp', stampPath(outfile))

def readStamp(outfile):

	if not os.path.exists(stampPath(outfile)):
		return None
	with open(stampPath(outfile)) as openfile:
		return openfile.read().strip()

def toInt(x):

	return None if x in (None, '') or (isinstance(x, float) and np.isnan(x)) else int(float(x))

def toFloat(x):

	return None if x in (None, '') or (isinstance(x, float) and np.isnan(x)) else float(x)

def buildSeriesSamples(series_key, geo_dir, annotated_dir):
	"""
	The regenerable `samples` section of one series: every sample of the 04 filtered metadata,
	with the 05 classifier columns overlaid where the series passed classification (05 is
	empty for a skipped series).

	Returns:
	--------
	Dict of GSM -> sample fields, sorted by GSM.
	"""
	geo_dataframe = pd.read_csv(f'{geo_dir}/archs4-{series_key}-geo_samples.tsv', sep='\t', dtype=str, keep_default_na=False)
	annotated_dataframe = pd.read_csv(f'{annotated_dir}/archs4-{series_key}-annotated.tsv', sep='\t', dtype=str, keep_default_na=False).set_index('geo_accession')
	samples = {}
	for row in geo_dataframe.sort_values('geo_accession').itertuples():
		sample = {'title': row.title, 'source_name': row.source_name, 'characteristics': row.characteristics, 'organism': row.organism,
				  'library_strategy': row.library_strategy, 'line_context': row.line_context.strip(), 'sample_index': toInt(row.sample_index),
				  'in_archs4': row.in_archs4.strip().lower() == 'true', 'alignedreads': toInt(row.alignedreads),
				  'ncbi_total_reads': toInt(row.ncbi_total_reads), 'archs4_pct_mapped': toFloat(row.archs4_pct_mapped)}
		if row.geo_accession in annotated_dataframe.index:
			annotated = annotated_dataframe.loc[row.geo_accession]
			sample.update({'sample_role': annotated['sample_role'], 'perturbation_type': annotated['perturbation_type'] or None,
						   'target_genes': [x for x in annotated['target_genes'].replace(';', ',').split(',') if x],
						   'classifier_group': annotated['group'] or None})
		else:
			sample.update({'sample_role': None, 'perturbation_type': None, 'target_genes': [], 'classifier_group': None})
		samples[row.geo_accession] = sample
	return samples

def refreshSeriesSamples(review_dir, geo_dir, annotated_dir):
	"""
	Rewrite the `samples` section of every series review file from the 04/05 metadata, leaving
	the curated sections alone, and create an unreviewed file for a series that has none yet.
	Run by hand after a filter or classifier rerun, then run checkSeriesReviewFiles.
	"""
	now = datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')
	created, changed = [], []
	for geo_file in sorted(os.listdir(geo_dir)):
		if not geo_file.endswith('-geo_samples.tsv'):
			continue
		series_key = geo_file[len('archs4-'):-len('-geo_samples.tsv')]
		path = f'{review_dir}/archs4-{series_key}.json'
		samples = buildSeriesSamples(series_key, geo_dir, annotated_dir)
		if os.path.exists(path):
			doc = readSeriesReview(path)
			if doc['samples'] == samples:
				continue
			changed.append(series_key)
		else:
			doc = {'series_key': series_key, 'schema_version': 1, 'status': 'unreviewed', 'note': '', 'triage': None, 'groups': {}, 'comparisons': []}
			created.append(series_key)
		doc['samples'] = samples
		doc['generatedAt'] = now
		writeSeriesReview(path, doc)
	print(f'[refreshSeriesSamples] {len(created)} created, {len(changed)} samples sections changed')
	return created, changed

def checkSeriesReviewFiles(review_dir, geo_dir):
	"""
	Fail loudly if the review files disagree with the 04 metadata or with themselves: a series
	without a file (or the reverse), samples differing from 04, a grouped GSM that is not a sample,
	a comparison naming a group that does not exist, a bad status or a duplicated comparison id.
	Also reports GSMs used in more than one primed_lof comparison, which is informational.
	"""
	problems = []
	geo_keys = {x[len('archs4-'):-len('-geo_samples.tsv')] for x in os.listdir(geo_dir) if x.endswith('-geo_samples.tsv')}
	files = {seriesReviewKey(x): f'{review_dir}/{x}' for x in os.listdir(review_dir) if isSeriesReviewFile(f'{review_dir}/{x}')}
	problems += [f'{x}: 04 metadata but no review file' for x in sorted(geo_keys - set(files))]
	problems += [f'{x}: review file but no 04 metadata' for x in sorted(set(files) - geo_keys)]
	comparison_ids, gsm_use = {}, {}
	for series_key, path in sorted(files.items()):
		doc = readSeriesReview(path)
		if doc['series_key'] != series_key:
			problems.append(f'{series_key}: series_key field is {doc["series_key"]}')
		if doc['status'] not in series_review_statuses:
			problems.append(f'{series_key}: status {doc["status"]!r}')
		if series_key in geo_keys:
			geo_gsms = set(pd.read_csv(f'{geo_dir}/archs4-{series_key}-geo_samples.tsv', sep='\t', usecols=['geo_accession'])['geo_accession'])
			if set(doc['samples']) != geo_gsms:
				problems.append(f'{series_key}: samples differ from 04 by {len(set(doc["samples"]) ^ geo_gsms)} GSMs (run refreshSeriesSamples)')
		missing = set(doc['groups']) - set(doc['samples'])
		if missing:
			problems.append(f'{series_key}: {len(missing)} grouped GSMs are not in samples, e.g. {sorted(missing)[:3]}')
		labels = {x['group'] for x in doc['groups'].values()}
		for comparison in doc['comparisons']:
			if comparison['id'] in comparison_ids:
				problems.append(f'{comparison["id"]}: comparison id in {series_key} and {comparison_ids[comparison["id"]]}')
			comparison_ids[comparison['id']] = series_key
			for label in [comparison['perturbation']] + comparison['controls']:
				if label not in labels:
					problems.append(f'{comparison["id"]}: group {label!r} does not exist')
			if doc['status'] == 'approved' and comparison.get('primed_lof', False):
				for gsm in comparisonArms(doc, comparison)[0]:
					gsm_use.setdefault(gsm, []).append(comparison['id'])
	shared = {x: y for x, y in gsm_use.items() if len(set(y)) > 1}
	print(f'[checkSeriesReviewFiles] {len(files)} files, {len(comparison_ids)} comparisons, {len(problems)} problems; '
		  f'{len(shared)} perturbation GSMs sit in more than one primed_lof comparison (clones or time points, or duplicated superseries)')
	if problems:
		raise ValueError('[checkSeriesReviewFiles] ' + '\n'.join(problems[:50]))

def archiveStaleOutputs(review_dir=series_review_dir, data_dir='data/archs4-census', archive=False, adopt_unstamped=False):
	"""
	Compare each approved series' counts, DESeq2 and sample PCA outputs with their stamps and report the stale
	ones. With archive=True, move the stale outputs, everything computed from them, and the merged
	tables to <data_dir>/archive/stale-<timestamp>/ (never deletes), so the scheduler reruns exactly
	those jobs. Check `squeue -u torred1 | grep archs4-` first.

	An output with no stamp is reported as unstamped and left alone; adopt_unstamped=True stamps it
	with the current inputs, i.e. declares it up to date. A comparison that has outputs but is no
	longer in its series file is reported as an orphan and not moved.

	Returns:
	--------
	Dict of reason -> list of paths that are (or would be) moved.
	"""
	timestamp = datetime.now().strftime('%Y%m%d_%H%M%S')
	archive_dir = f'{data_dir}/archive/stale-{timestamp}'
	gsea_dir = f'{data_dir}/s04-gsea.dir'
	moves, unstamped, orphans, adopted = {}, [], [], 0
	expected_ids = set()

	def stale(path, reason):
		moves.setdefault(reason, []).append(path)

	for filename in sorted(os.listdir(review_dir)):
		path = f'{review_dir}/{filename}'
		if not isSeriesReviewFile(path):
			continue
		series_key = seriesReviewKey(path)
		doc = readSeriesReview(path)
		if doc['status'] != 'approved':
			continue

		# Counts, direct arm preferred as in the job generators
		direct_counts = f'{data_dir}/s02-counts.dir/01-direct/{series_key}/archs4-{series_key}-counts.tsv.gz'
		reprocessed_counts = f'{data_dir}/s02-counts.dir/02-reprocessed/{series_key}/archs4-{series_key}-counts.tsv.gz'
		counts_file, expected = (direct_counts, countsStamp(doc['groups'])) if os.path.exists(direct_counts) else (reprocessed_counts, countsStamp(usedGsms(doc)))
		counts_stale = False
		if os.path.exists(counts_file):
			found = readStamp(counts_file)
			if found is None:
				if adopt_unstamped:
					writeStamp(counts_file, expected)
					adopted += 1
				else:
					unstamped.append(counts_file)
			elif found != expected:
				counts_stale = True
				stale(counts_file, 'counts')
				stale(stampPath(counts_file), 'counts')

		# The FASTQ arm resolves SRRs only for the GSMs that existed then
		resolution_file = f'{data_dir}/s02-counts.dir/02-reprocessed/{series_key}/archs4-{series_key}-gsm_to_srr.json'
		if os.path.exists(resolution_file) and not os.path.exists(direct_counts):
			with open(resolution_file) as openfile:
				resolved = {x['geo_accession'] for x in json.load(openfile)['samples']}
			if not set(usedGsms(doc)) <= resolved:
				stale(resolution_file, 'srr_resolution')

		# Sample PCA of the whole series, stale with its counts or its grouping
		pca_dir = f'{data_dir}/s08-sample_pca.dir'
		series_pca_file = f'{pca_dir}/01-series/{series_key}/archs4-{series_key}-pca_coordinates.csv'
		if os.path.exists(series_pca_file):
			found = readStamp(series_pca_file)
			if found is None:
				unstamped.append(series_pca_file)
			elif counts_stale or found != seriesPcaStamp(doc):
				stale(os.path.dirname(series_pca_file), 'sample_pca')

		# DESeq2 per comparison
		for comparison in doc['comparisons']:
			comparison_pca_file = f'{pca_dir}/02-comparison/{comparison["id"]}/archs4-{comparison["id"]}-pca_coordinates.csv'
			if os.path.exists(comparison_pca_file):
				found = readStamp(comparison_pca_file)
				if found is None:
					unstamped.append(comparison_pca_file)
				elif counts_stale or found != comparisonPcaStamp(doc, comparison):
					stale(os.path.dirname(comparison_pca_file), 'sample_pca')
			expected_ids.add(comparison['id'])
			deseq_dir = f'{data_dir}/s03-deseq.dir/{comparison["id"]}'
			deseq_file = f'{deseq_dir}/archs4-{comparison["id"]}-deseq2.tsv'
			if not os.path.exists(deseq_file):
				continue
			found, expected = readStamp(deseq_file), deseqStamp(doc, comparison)
			if found is None and not counts_stale:
				if adopt_unstamped:
					writeStamp(deseq_file, expected)
					adopted += 1
				else:
					unstamped.append(deseq_file)
			elif counts_stale or found != expected:
				stale(deseq_dir, 'deseq2')
				for sub in sorted(os.listdir(gsea_dir)) if os.path.isdir(gsea_dir) else []:
					if os.path.isdir(f'{gsea_dir}/{sub}/{comparison["id"]}'):
						stale(f'{gsea_dir}/{sub}/{comparison["id"]}', 'downstream')

	# Outputs of comparisons no file mentions
	deseq_root = f'{data_dir}/s03-deseq.dir'
	if os.path.isdir(deseq_root):
		orphans = sorted(x for x in os.listdir(deseq_root) if x not in expected_ids and os.path.isdir(f'{deseq_root}/{x}'))

	# Merged tables are rebuilt from everything, so any stale output stales them all
	if moves:
		for name in ['s05-correlations.dir', 's06-dimensionality_reduction.dir', 's08-sample_pca.dir/03-metrics']:
			if os.path.exists(f'{data_dir}/{name}'):
				stale(f'{data_dir}/{name}', 'merged')
		for sub in sorted(os.listdir(gsea_dir)) if os.path.isdir(gsea_dir) else []:
			if sub.endswith('merged') and os.path.isdir(f'{gsea_dir}/{sub}'):
				stale(f'{gsea_dir}/{sub}', 'merged')

	print(f'[archiveStaleOutputs] {sum(len(x) for x in moves.values())} paths stale ({", ".join(f"{len(y)} {x}" for x, y in moves.items()) or "none"}); '
		  f'{len(unstamped)} unstamped (left alone), {adopted} stamped now, {len(orphans)} orphan comparison dirs (left alone)')
	for reason, paths in moves.items():
		for x in paths[:200]:
			print(f'  {reason}: {x}')
	if archive:
		for paths in moves.values():
			for x in paths:
				destination = f'{archive_dir}/{os.path.relpath(x, data_dir)}'
				os.makedirs(os.path.dirname(destination), exist_ok=True)
				shutil.move(x, destination)
		print(f'[archiveStaleOutputs] moved to {archive_dir}')
	return moves


#######################################################
#######################################################
########## S5. Comparison lists
#######################################################
#######################################################

#############################################
########## 1. Primed loss-of-function comparisons
#############################################

def exportPrimedLofComparisons(infiles, outfile):
	"""
	Write the comparisons of approved series flagged primed_lof in the review JSON, one row per
	comparison, for downstream pipelines (lineage-scores reads this instead of its own copy).

	Parameters:
	-----------
	infiles : list
		The per-series review files. Each comparison carries target_genes (list of HGNC symbols),
		perturbation_type (KO/KD/Het/Degron/CRISPRi/OE/point_mutant/drug/control/...),
		primed_lof (bool) and cell_context (primed/naive/unknown)
	outfile : str
		Path to the comparison TSV: comparison_id, series_key, target_genes (';'-joined),
		perturbation_type, cell_context, note
	"""
	# Read
	review = {os.path.basename(x)[len('archs4-'):-len('.json')]: readSeriesReview(x) for x in infiles}

	# Collect primed loss-of-function comparisons of approved series
	rows = []
	for series_key, doc in sorted(review.items()):
		if doc['status'] != 'approved':
			continue
		for comparison in doc['comparisons']:
			if not comparison.get('primed_lof', False):
				continue
			rows.append({
				'comparison_id': comparison['id'],
				'series_key': series_key,
				'target_genes': ';'.join(comparison.get('target_genes', [])),
				'perturbation_type': comparison.get('perturbation_type', ''),
				'cell_context': comparison.get('cell_context', ''),
				'note': comparison.get('note', ''),
			})
	result_dataframe = pd.DataFrame(rows, columns=['comparison_id', 'series_key', 'target_genes', 'perturbation_type', 'cell_context', 'note'])

	# Write
	result_dataframe.to_csv(f'{outfile}.tmp', sep='\t', index=False)

	# Export
	os.rename(f'{outfile}.tmp', outfile)
	print(f'[exportPrimedLofComparisons] {len(result_dataframe)} comparisons -> {outfile}')

#######################################################
#######################################################
########## S6. Sample PCA
#######################################################
#######################################################

#############################################
########## 1. Sample PCA metrics
#############################################
# One row per comparison, read off its own PCA (run_sample_pca in archs4-census.R).
# Distances are Euclidean on the raw PC scores of the first pca_metric_pcs components,
# which already weights each component by its variance. A sample is judged against its
# own arm with itself left out, so it cannot pull its own centroid towards itself. In a
# 3-sample arm that leave-one-out ratio is large by chance about 10% of the time, so
# those arms get the stricter pca_outlier_ratio_n3 (about the top 5%).
# Metrics that need two samples in each arm (separation, silhouette, misplaced) or
# three in one (outliers) are left empty below that, not guessed.
pca_metric_pcs = 3
pca_no_separation = 1.5
pca_outlier_ratio = 2.5
pca_outlier_ratio_n3 = 4.0
pca_batch_min_eta2 = 0.5
pca_batch_margin = 0.1

def parseCharacteristics(text):

	# 'cell type: ESC,treatment: vehicle' -> {'cell type': 'ESC', 'treatment': 'vehicle'}; a comma
	# only starts a new field when a 'key:' follows it
	fields = {}
	for part in re.split(r',(?=[^,:]+:)', text or ''):
		if ':' in part:
			key, value = part.split(':', 1)
			fields[key.strip().lower()] = value.strip()
	return fields

def etaSquared(values, labels):

	# Share of the variance of values explained by the label means
	values, labels = np.asarray(values, dtype=float), np.asarray(labels)
	total = ((values - values.mean()) ** 2).sum()
	if total == 0:
		return 0.0
	between = sum((labels == x).sum() * (values[labels == x].mean() - values.mean()) ** 2 for x in np.unique(labels))
	return float(between / total)

def comparisonPcaMetrics(coordinates_dataframe, variance_dataframe):
	"""
	The separation, misplaced-sample, outlier and batch-axis metrics of one comparison PCA.

	Returns:
	--------
	Dict of metric -> value, with a pca_flags list.
	"""
	pcs = [x for x in variance_dataframe['pc'] if x in coordinates_dataframe.columns][:pca_metric_pcs]
	variance = dict(zip(variance_dataframe['pc'], variance_dataframe['variance_explained']))
	arm = coordinates_dataframe['role'].values
	scores = coordinates_dataframe[pcs].values
	gsms = coordinates_dataframe['geo_accession'].values
	nr_perturbation, nr_control = int((arm == 'perturbation').sum()), int((arm == 'control').sum())
	result = {'n_perturbation': nr_perturbation, 'n_control': nr_control, 'n_pcs': len(variance_dataframe),
			  'pc1_var': round(variance.get('PC1', np.nan), 4), 'pc2_var': round(variance.get('PC2', np.nan), 4)}
	flags = []
	both_replicated = min(nr_perturbation, nr_control) >= 2

	# Separation of the arms along each component, |difference of means| / pooled SD
	separations = {}
	if both_replicated:
		for i, pc in enumerate(pcs):
			x, y = scores[arm == 'perturbation', i], scores[arm == 'control', i]
			pooled = np.sqrt(((len(x) - 1) * x.var(ddof=1) + (len(y) - 1) * y.var(ddof=1)) / (len(x) + len(y) - 2))
			separations[pc] = float(abs(x.mean() - y.mean()) / pooled) if pooled > 0 else np.inf
		best_pc = max(separations, key=separations.get)
		result.update({'pc1_sep': round(separations['PC1'], 2), 'best_pc': best_pc, 'best_pc_var': round(variance[best_pc], 4), 'best_sep': round(separations[best_pc], 2)})
		if separations[best_pc] < pca_no_separation:
			flags.append('no separation')

		# Silhouette on the first two components
		from sklearn.metrics import silhouette_score
		result['silhouette'] = round(float(silhouette_score(scores[:, :2], arm)), 2) if len(gsms) > 2 else None

		# Samples that sit among the other arm on the best separating component: inside its
		# range, or past its mean. Judged in one dimension because distances to a 2- or
		# 3-sample centroid in several dimensions call a sample misplaced by chance
		best = scores[:, pcs.index(best_pc)]
		misplaced = []
		for i in range(len(gsms)):
			own = best[(arm == arm[i]) & (np.arange(len(gsms)) != i)]
			other = best[arm != arm[i]]
			if other.min() <= best[i] <= other.max() or np.sign(other.mean() - own.mean()) * (best[i] - other.mean()) > 0:
				misplaced.append(gsms[i])
		result['misplaced'] = ';'.join(misplaced)
		if misplaced:
			flags.append('sample with other arm')

	# Samples far from the rest of their own arm, relative to that rest's own spread
	outliers = []
	for label in ['perturbation', 'control']:
		members = np.where(arm == label)[0]
		if len(members) < 3:
			continue
		for i in members:
			rest = members[members != i]
			spread = np.median([np.linalg.norm(scores[a] - scores[b]) for j, a in enumerate(rest) for b in rest[j + 1:]])
			if spread > 0 and np.linalg.norm(scores[i] - scores[rest].mean(axis=0)) > (pca_outlier_ratio_n3 if len(members) == 3 else pca_outlier_ratio) * spread:
				outliers.append(gsms[i])
	result['outliers'] = ';'.join(outliers)
	if outliers:
		flags.append('outlier')

	# A metadata field that explains PC1 or PC2 better than the arms do
	fields = pd.DataFrame([parseCharacteristics(x) for x in coordinates_dataframe['characteristics'].fillna('')])
	fields['source_name'] = coordinates_dataframe['source_name'].fillna('').values
	best = None
	for pc in pcs[:2]:
		arm_eta2 = etaSquared(coordinates_dataframe[pc], arm)
		for field in fields.columns:
			labels = fields[field].fillna('').astype(str).values
			if len(set(labels)) < 2 or len(set(labels)) == len(labels):
				continue
			eta2 = etaSquared(coordinates_dataframe[pc], labels)
			if eta2 >= pca_batch_min_eta2 and eta2 > arm_eta2 + pca_batch_margin and (best is None or eta2 > best[2]):
				best = (field, pc, eta2, arm_eta2)
	if best:
		result.update({'batch_field': best[0], 'batch_pc': best[1], 'batch_eta2': round(best[2], 2), 'arm_eta2': round(best[3], 2)})
		flags.append(f'batch axis: {best[0]}')
	result['pca_flags'] = ';'.join(flags)
	return result

def calculateSamplePcaMetrics(infiles, outfile):
	"""
	PCA metrics of every comparison, one row per comparison.

	Parameters:
	-----------
	infiles : list
		Each comparison's archs4-<comparison_id>-pca_coordinates.csv; its pca_variance.csv is read
		from beside it
	outfile : str
		Path to the metrics TSV: comparison_id, series_key, arm sizes, variance of PC1/PC2, best
		separating PC and its separation, silhouette, misplaced and outlier GSMs (';'-joined),
		batch field, pca_flags (';'-joined)
	"""
	rows = []
	for coordinates_file in sorted(x for x in infiles if x.endswith('-pca_coordinates.csv')):
		coordinates_dataframe = pd.read_csv(coordinates_file)
		variance_dataframe = pd.read_csv(coordinates_file.replace('pca_coordinates.csv', 'pca_variance.csv'))
		row = {'comparison_id': coordinates_dataframe['scope'].iloc[0], 'series_key': coordinates_dataframe['series_key'].iloc[0]}
		row.update(comparisonPcaMetrics(coordinates_dataframe, variance_dataframe))
		rows.append(row)
	columns = ['comparison_id', 'series_key', 'n_perturbation', 'n_control', 'n_pcs', 'pc1_var', 'pc2_var', 'pc1_sep', 'best_pc', 'best_pc_var', 'best_sep',
			   'silhouette', 'misplaced', 'outliers', 'batch_field', 'batch_pc', 'batch_eta2', 'arm_eta2', 'pca_flags']
	result_dataframe = pd.DataFrame(rows).reindex(columns=columns)

	# Write
	result_dataframe.to_csv(f'{outfile}.tmp', sep='\t', index=False)

	# Export
	os.rename(f'{outfile}.tmp', outfile)
	nr_flagged = (result_dataframe['pca_flags'].fillna('') != '').sum()
	print(f'[calculateSamplePcaMetrics] {len(result_dataframe)} comparisons, {nr_flagged} with a PCA flag -> {outfile}')

#######################################################
#######################################################
########## S7. Publication metadata
#######################################################
#######################################################

#############################################
########## 1. Series publications
#############################################
# GEO's sample fields rarely say what state the cells were in beyond "hPSC", while the series
# summary and the paper itself do. This keeps, per series, the GEO series record, the PubMed
# record of every linked paper and the PMC full text where it is open access, as plain text to
# search for mentions of a naive state.

GEO_SERIES_URL = 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi'
EFETCH_URL     = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi'

# Series record fields written out, in this order, with their labels
geo_series_fields = [
	('title', 'Title'), ('type', 'Type'), ('submission_date', 'Submitted'), ('summary', 'Summary'),
	('overall_design', 'Overall design'), ('pubmed_id', 'PubMed IDs'), ('relation', 'Relations'), ('contributor', 'Contributors'),
]

# PMC articles searched for a series' accession when it links no paper. The hits may reuse the
# data rather than report it, so only their title and abstract are kept.
max_citing_articles = 5

def fetchUrlText(url, params):
	"""
	GET a URL and return its body as text, retrying with backoff.

	Parameters:
	-----------
	url : str
		The endpoint
	params : dict
		Query parameters

	Returns:
	--------
	The response body
	"""
	full_url = f'{url}?{urllib.parse.urlencode(params)}'
	last_error = None
	for attempt in range(1, 6):
		try:
			with urllib.request.urlopen(full_url, timeout=60) as response:
				return response.read().decode('utf-8', errors='replace')
		except Exception as e:
			last_error = e
			time.sleep(5 * attempt)
	raise RuntimeError(f'[fetchUrlText] {full_url} did not download after 5 attempts ({last_error})')

def fetchGeoSeriesRecord(accession):
	"""
	Get a GEO series' own record (not its samples) from GEO's brief SOFT view.

	Parameters:
	-----------
	accession : str
		A single GSE accession

	Returns:
	--------
	Dict mapping each !Series_ field to its list of values
	"""
	text = fetchUrlText(GEO_SERIES_URL, {'acc': accession, 'targ': 'self', 'form': 'text', 'view': 'brief'})
	time.sleep(GEO_SLEEP_SECONDS)
	record = {}
	for line in text.splitlines():
		if line.startswith('!Series_'):
			key, _, value = line[len('!Series_'):].partition(' = ')
			record.setdefault(key, []).append(value.strip())
	return record

def elementText(element):

	# All text under an element, whitespace collapsed
	return re.sub(r'\s+', ' ', ''.join(element.itertext())).strip() if element is not None else ''

def fetchPubmedRecords(pmids):
	"""
	Get the PubMed record of each paper: title, journal, year, DOI, PMC ID, abstract, MeSH terms
	and keywords.

	Parameters:
	-----------
	pmids : list
		PubMed IDs

	Returns:
	--------
	List of dicts, one per paper found
	"""
	if not pmids:
		return []
	root = sraPostXml(EFETCH_URL, {'db': 'pubmed', 'id': ','.join(pmids), 'retmode': 'xml'})
	time.sleep(GEO_SLEEP_SECONDS)
	records = []
	for article in root.findall('PubmedArticle'):
		article_ids = {x.get('IdType'): x.text for x in article.findall('.//PubmedData/ArticleIdList/ArticleId')}
		abstract = []
		for section in article.findall('.//Abstract/AbstractText'):
			label = section.get('Label')
			abstract.append(f'{label}: {elementText(section)}' if label else elementText(section))
		records.append({
			'pmid': article.findtext('.//MedlineCitation/PMID'),
			'title': elementText(article.find('.//ArticleTitle')),
			'journal': article.findtext('.//Journal/Title') or '',
			'year': article.findtext('.//JournalIssue/PubDate/Year') or article.findtext('.//JournalIssue/PubDate/MedlineDate') or '',
			'doi': article_ids.get('doi', ''),
			'pmc': article_ids.get('pmc', ''),
			'abstract': '\n'.join(abstract),
			'mesh': [elementText(x.find('DescriptorName')) for x in article.findall('.//MeshHeading')],
			'keywords': [elementText(x) for x in article.findall('.//Keyword')],
		})
	return records

def fetchPmcFullText(pmc_id):
	"""
	Get an article's full text from PMC, one entry per top-level body or back-matter section
	(figure and table captions and the data availability statement included). Only open-access
	articles carry a body.

	Parameters:
	-----------
	pmc_id : str
		PMC ID, e.g. PMC11792058

	Returns:
	--------
	List of (section title, list of paragraphs), empty when PMC has no full text
	"""
	root = sraPostXml(EFETCH_URL, {'db': 'pmc', 'id': pmc_id, 'retmode': 'xml'})
	time.sleep(GEO_SLEEP_SECONDS)
	article = root.find('article')
	if article is None or article.find('body') is None:
		return []
	sections = []
	for part in [article.find('body'), article.find('back')]:
		if part is None:
			continue
		for section in part.findall('sec'):
			paragraphs = [elementText(x) for x in section.iter('p') if elementText(x)]
			if paragraphs:
				sections.append((elementText(section.find('title')) or 'Untitled', paragraphs))
	return sections

def searchPmcAccession(accession):
	"""
	Search PMC for articles mentioning a GEO accession.

	Parameters:
	-----------
	accession : str
		A single GSE accession

	Returns:
	--------
	List of PMC IDs (PMC-prefixed), at most max_citing_articles
	"""
	root = sraPostXml(SRA_ESEARCH_URL, {'db': 'pmc', 'term': f'"{accession}"', 'retmax': max_citing_articles})
	time.sleep(GEO_SLEEP_SECONDS)
	return [f'PMC{x.text}' for x in root.findall('.//IdList/Id')]

def fetchPmcFrontMatter(pmc_ids):
	"""
	Get the title, journal, year and abstract of PMC articles.

	Parameters:
	-----------
	pmc_ids : list
		PMC IDs

	Returns:
	--------
	List of dicts, one per article
	"""
	if not pmc_ids:
		return []
	root = sraPostXml(EFETCH_URL, {'db': 'pmc', 'id': ','.join(pmc_ids), 'retmode': 'xml'})
	time.sleep(GEO_SLEEP_SECONDS)
	records = []
	for article in root.findall('article'):
		meta = article.find('.//article-meta')
		pmc_id = next((x.text for x in meta.findall('article-id') if x.get('pub-id-type') in ['pmc', 'pmcid']), '')
		records.append({
			'pmc': pmc_id if pmc_id.startswith('PMC') else f'PMC{pmc_id}',
			'title': elementText(meta.find('.//article-title')),
			'journal': elementText(article.find('.//journal-title')),
			'year': meta.findtext('.//pub-date/year') or '',
			'abstract': elementText(meta.find('abstract')),
		})
	return records

def fetchSeriesPublications(infiles, outfile, series_key):
	"""
	Write the publication metadata of one series as plain text: the GEO series record of every
	accession in the series key (and of any SuperSeries they belong to), the PubMed record of
	every linked paper, and its PMC full text when open access. A series that links no paper
	gets the title and abstract of PMC articles mentioning its accessions instead.

	Parameters:
	-----------
	infiles : str
		This series' review JSON (only to tie the job to the series)
	outfile : str
		Path to the text file
	series_key : str
		The review's hyphen-joined series key
	"""
	# GEO series records, adding the SuperSeries of each accession
	accessions = series_key.split('-')
	records = {}
	for accession in accessions:
		records[accession] = fetchGeoSeriesRecord(accession)
		for relation in records[accession].get('relation', []):
			if relation.startswith('SubSeries of: '):
				parent = relation[len('SubSeries of: '):].strip()
				if parent not in accessions:
					accessions.append(parent)

	# PubMed records of every linked paper, in order of first mention
	pmids = list(dict.fromkeys(x for accession in accessions for x in records[accession].get('pubmed_id', [])))
	papers = fetchPubmedRecords(pmids)
	full_texts = {x['pmc']: fetchPmcFullText(x['pmc']) for x in papers if x['pmc']}

	# Without a linked paper, PMC articles mentioning the accessions
	citing = []
	if not papers:
		citing_ids = list(dict.fromkeys(x for accession in series_key.split('-') for x in searchPmcAccession(accession)))
		citing = fetchPmcFrontMatter(citing_ids[:max_citing_articles])

	# Text
	lines = [f'# {series_key}', '',
			 f'GEO series: {", ".join(accessions)}',
			 f'PubMed: {", ".join(pmids) or "none linked"}',
			 f'PMC full text: {", ".join(x for x, y in full_texts.items() if y) or "none"}', '']
	for accession in accessions:
		lines += [f'## GEO {accession}', '']
		for field, label in geo_series_fields:
			values = records[accession].get(field, [])
			if not values:
				continue
			if field in ['summary', 'overall_design']:
				lines += [f'{label}:', ' '.join(values), '']
			else:
				lines += [f'{label}: {"; ".join(values)}']
		lines += ['']
	for paper in papers:
		lines += [f'## PubMed {paper["pmid"]}', '',
				  f'Title: {paper["title"]}',
				  f'Journal: {paper["journal"]} ({paper["year"]})',
				  f'DOI: {paper["doi"]}', f'PMC: {paper["pmc"]}',
				  f'MeSH: {"; ".join(paper["mesh"])}',
				  f'Keywords: {"; ".join(paper["keywords"])}', '',
				  'Abstract:', paper['abstract'], '']
		sections = full_texts.get(paper['pmc'], [])
		if paper['pmc'] and not sections:
			lines += [f'(No full text in PMC for {paper["pmc"]}: not open access)', '']
		for title, paragraphs in sections:
			lines += [f'### {title}', ''] + [y for x in paragraphs for y in [x, '']]
	if citing:
		lines += ['## PMC articles mentioning the accession (no linked paper; may reuse the data rather than report it)', '']
		for article in citing:
			lines += [f'### {article["pmc"]}: {article["title"]}', f'Journal: {article["journal"]} ({article["year"]})', '',
					  'Abstract:', article['abstract'], '']

	# Write
	with open(f'{outfile}.tmp', 'w') as openfile:
		openfile.write('\n'.join(lines) + '\n')

	# Export
	os.rename(f'{outfile}.tmp', outfile)
	print(f'[fetchSeriesPublications] {series_key}: {len(accessions)} GEO series, {len(papers)} papers, '
		  + f'{sum(1 for x in full_texts.values() if x)} full texts, {len(citing)} citing articles -> {outfile}')
