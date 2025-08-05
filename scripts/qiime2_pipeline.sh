#!/bin/bash

# QIIME2 Pipeline for 16S rRNA Amplicon Analysis
# Author: Vaishnavi Goyal

# Step 0: Download Raw Data
echo "Downloading data..."
while read acc; do
    fasterq-dump --split-files --progress $acc
done < ../data/sample_accessions.txt

# Step 1: Import Data
qiime tools import \
  --type 'SampleData[PairedEndSequencesWithQuality]' \
  --input-path ../metadata/manifest.tsv \
  --output-path demux.qza \
  --input-format PairedEndFastqManifestPhred33V2

# Step 2: Visualize Demultiplexed Data
qiime demux summarize \
  --i-data demux.qza \
  --o-visualization demux-summary.qzv

# Step 3: DADA2 Denoising
qiime dada2 denoise-paired \
  --i-demultiplexed-seqs demux.qza \
  --p-trim-left-f 10 \
  --p-trim-left-r 10 \
  --p-trunc-len-f 180 \
  --p-trunc-len-r 160 \
  --o-table table.qza \
  --o-representative-sequences rep-seqs.qza \
  --o-denoising-stats denoising-stats.qza

# Step 4: Summarize DADA2 Output
qiime feature-table summarize \
  --i-table table.qza \
  --o-visualization table.qzv \
  --m-sample-metadata-file ../metadata/metadata.tsv

qiime metadata tabulate \
  --m-input-file denoising-stats.qza \
  --o-visualization denoising-stats.qzv

# Step 5: Phylogenetic Tree Construction
qiime alignment mafft \
  --i-sequences rep-seqs.qza \
  --o-alignment aligned_reps_seq.qza

qiime alignment mask \
  --i-alignment aligned_reps_seq.qza \
  --o-masked-alignment masked-aligned-rep-seqs.qza

qiime phylogeny fasttree \
  --i-alignment masked-aligned-rep-seqs.qza \
  --o-tree unrooted_tree.qza

qiime phylogeny midpoint-root \
  --i-tree unrooted_tree.qza \
  --o-rooted-tree rooted_tree.qza

# Step 6: Diversity Analysis
qiime diversity core-metrics-phylogenetic \
  --i-phylogeny rooted_tree.qza \
  --i-table table.qza \
  --p-sampling-depth 4000 \
  --m-metadata-file ../metadata/metadata.tsv \
  --output-dir core-metrics-results

qiime diversity alpha-group-significance \
  --i-alpha-diversity core-metrics-results/faith_pd_vector.qza \
  --m-metadata-file ../metadata/metadata.tsv \
  --o-visualization core-metrics-results/faith_pd_group_significance.qzv

qiime diversity alpha-group-significance \
  --i-alpha-diversity core-metrics-results/evenness_vector.qza \
  --m-metadata-file ../metadata/metadata.tsv \
  --o-visualization core-metrics-results/evenness_group.qzv

qiime diversity alpha-group-significance \
  --i-alpha-diversity core-metrics-results/shannon_vector.qza \
  --m-metadata-file ../metadata/metadata.tsv \
  --o-visualization core-metrics-results/shannon_group.qzv

# Step 7: Taxonomic Classification (Training)
qiime tools import \
  --type 'FeatureData[Sequence]' \
  --input-path silva_132_99_18S_sub.fna \
  --output-path silva132_99_sub.qza

qiime tools import \
  --type 'FeatureData[Taxonomy]' \
  --input-format HeaderlessTSVTaxonomyFormat \
  --input-path taxonomy_7_levels_sub.txt \
  --output-path silva132_99_ref_taxonomy_sub.qza

qiime feature-classifier extract-reads \
  --i-sequences silva132_99_sub.qza \
  --p-f-primer CCAGCASCYGCGGTAATTCC \
  --p-r-primer ACTTTCGTTCTTGATYRA \
  --p-trunc-len 150 \
  --o-reads silva132_99_ref_seqs.qza

qiime feature-classifier fit-classifier-naive-bayes \
  --i-reference-reads silva132_99_ref_seqs.qza \
  --i-reference-taxonomy silva132_99_ref_taxonomy_sub.qza \
  --o-classifier classifier.qza

# Step 8: Classify Sequences
qiime feature-classifier classify-sklearn \
  --i-classifier classifier.qza \
  --i-reads rep-seqs.qza \
  --o-classification taxonomy.qza

# Step 9: Visualize Taxonomy
qiime metadata tabulate \
  --m-input-file taxonomy.qza \
  --o-visualization taxonomy.qzv

qiime taxa barplot \
  --i-table core-metrics-results/rarefied_table.qza \
  --i-taxonomy taxonomy.qza \
  --m-metadata-file ../metadata/metadata.tsv \
  --o-visualization taxa_bar_plots.qzv
