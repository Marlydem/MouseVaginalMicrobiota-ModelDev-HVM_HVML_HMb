#All HVM and HVML seqs of progression over time and challenges/to match flow data
%%%%%%%%%%%%%%%%%%%%%%%%%% Qiime2 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# To activate this environment, use                                                                                           
conda activate qiime2-amplicon-2024.10
#To deactivate an active environment, use                                                                                    
conda deactivate
  
##### Prep raw seqs and files
# All of the below commands assume you are in the following directory
cd /Users/marlydmejia/Desktop/Patras_Lab/BCM_16Sseq_and_metadata/RawSequencesZip

#####assuming all the folders have already been opened/unzipped from prior individual analyses#####
# convert to .gz
#repeat for all folders that need to be prepped
for f in `ls RawSequences_HUVAMI_1`; do
bzcat RawSequences_HUVAMI_1/$f/*.1.fq.bz2 | gzip -c > RawSequences_HUVAMI_1/$f/$f.1.fq.gz;
bzcat RawSequences_HUVAMI_1/$f/*.2.fq.bz2 | gzip -c > RawSequences_HUVAMI_1/$f/$f.2.fq.gz;
done

#skip converting from .bz2 to gz since already done - jump to manifest - included in manifest where the extension will be changed in the following block of code

# Remove the bz2 compressed files, to reduce duplication
# this command will give you a list of all the files that will be found with the "find" command. These are the files that will then be pipped into the remove command
find RawSequences_HUVAMI_1 -name "*.bz2" | less
# Use Ctrl+Z or Ctrl+C to exit list back to command line
#Actual remove command (only do if you are sure the list being pipped has the correct files). "xargs" is a tool that can read a list of e.g. filenames and do the same command on them at once - kind of like a loop. https://ss64.com/osx/xargs.html
find RawSequences_HUVAMI_1 -name "*.bz2" | xargs rm
#cat manifest-HVML_V1.txt | sed "s/bz2/gz/g" > manifest-HVML_V2.txt


# update your manifest file (“sed” is the commandline search and replace)
cd /Users/marlydmejia/Library/CloudStorage/OneDrive-BaylorCollegeofMedicine/Desktop\ Documents-\ Patras\ Lab/Proposals/Manuscripts/Mine/2024_Microbiota_on_pathogen_immunity/seqcoast

##### START PROCESSING #####
qiime tools import \
--type 'SampleData[PairedEndSequencesWithQuality]' \
--input-path manifest_MurImmune_reseq_xtrasamples_local.txt \
--output-path mousemodels_paired-end-demux.qza \
--input-format PairedEndFastqManifestPhred33V2
#Imported HMBpaper_finalmanifest_V2.txt as PairedEndFastqManifestPhred33V2 to paired-end-demux.qza
#includes individual human samples and the original HMb, plus the second set of HMb (for earliest generations comparison)
#qiime tools peek mousemodels_paired-end-demux.qza
#UUID:        93c3e470-2519-4f0d-9a98-d553e7ce4abf
#Type:        SampleData[PairedEndSequencesWithQuality]
#Data format: SingleLanePerSamplePairedEndFastqDirFmt    

#just to view
"mkdir Output
mkdir Visualization
mkdir exported"

qiime demux summarize \
--i-data mousemodels_paired-end-demux.qza \
--o-visualization Visualization/mousemodels_demux.qzv
#Saved Visualization to: Visualization/demux.qzv

"qiime tools view Visualization/mousemodels_demux.qzv

mkdir qiime2-read-joining-tutorial"

#READ-JOINING TO MATCH END-PAIRS
qiime vsearch merge-pairs \
--i-demultiplexed-seqs mousemodels_paired-end-demux.qza \
--p-truncqual 15 \
--o-merged-sequences qiime2-read-joining-tutorial/mousemodels_demux-joined_final.qza \
--o-unmerged-sequences qiime2-read-joining-tutorial/mousemodels_demux-unjoined.qza

qiime demux summarize \
--i-data qiime2-read-joining-tutorial/mousemodels_demux-joined_final.qza \
--o-visualization qiime2-read-joining-tutorial/mousemodels_demux-joined.qzv

#QUALITY FILTERING (referenced Qiita processing info on split libraries)
#qiime quality-filter changed from quality-filterq-score-joined
qiime quality-filter q-score \
--i-demux qiime2-read-joining-tutorial/mousemodels_demux-joined_final.qza \
--p-min-quality 3 \
--p-quality-window 3 \
--p-min-length-fraction 0.75 \
--p-max-ambiguous 0 \
--o-filtered-sequences qiime2-read-joining-tutorial/mousemodels_demux-joined-filtered.qza \
--o-filter-stats qiime2-read-joining-tutorial/mousemodels_demux-joined-filter-stats.qza
#Saved SampleData[JoinedSequencesWithQuality] to: qiime2-read-joining-tutorial/demux-joined-filtered.qza
#Saved QualityFilterStats to: qiime2-read-joining-tutorial/demux-joined-filter-stats.qza

qiime deblur denoise-16S \
--i-demultiplexed-seqs qiime2-read-joining-tutorial/mousemodels_demux-joined-filtered.qza \
--p-trim-length 200 \
--p-sample-stats \
--p-mean-error 0.005 \
--p-indel-prob 0.01 \
--p-indel-max 3 \
--p-min-reads 0 \
--p-min-size 2 \
--p-jobs-to-start 5 \
--o-representative-sequences rep-seqs_mousemodels.qza \
--o-table table_mousemodels.qza \
--o-stats deblur-stats_mousemodels.qza
# Saved FeatureTable[Frequency] to: table_mousemodels.qza
# Saved FeatureData[Sequence] to: rep-seqs_mousemodels.qza
# Saved DeblurStats to: deblur-stats_mousemodels.qza

qiime tools export \
--input-path table_mousemodels.qza \
--output-path exported/table_mousemodels
biom convert -i exported/table_mousemodels/feature-table.biom -o exported/table_mousemodels/OTU_table.txt --to-tsv --header-key taxonomy

#ended above
#Visualize demux joined filter stats and deblur
qiime metadata tabulate \
--m-input-file qiime2-read-joining-tutorial/mousemodels_demux-joined-filter-stats.qza \
--o-visualization Visualization/mousemodels_demux-joined-filter-stats.qzv
# Saved Visualization to: Visualization/demux-joined-filter-stats.qzv

qiime deblur visualize-stats \
--i-deblur-stats deblur-stats_mousemodels.qza \
--o-visualization Visualization/deblur-stats.qzv
# Saved Visualization to: Visualization/deblur-stats.qzv

qiime feature-table tabulate-seqs \
--i-data rep-seqs_mousemodels.qza \
--o-visualization Visualization/rep-seqs_mousemodels.qzv
# Saved Visualization to: Visualization/rep-seqs_mousemodels_final.qzv

qiime tools export \
--input-path rep-seqs_mousemodels.qza \
--output-path exported/rep-seqs_mousemodels
#Exported rep-seqs_mousemodels.qza as DNASequencesDirectoryFormat to directory exported/rep-seqs_mousemodels

#### integrating taxonomy and phylogeny

#using new Greengenes2 reference. Install plugin. re-cache qiime2
#cite McDonald et al bioRxiv 2022
"
pip install q2-greengenes2
wget http://ftp.microbio.me/greengenes_release/2022.10/2022.10.backbone.full-length.fna.qza
wget http://ftp.microbio.me/greengenes_release/current/2022.10.phylogeny.md5.nwk.qza
"
#non-V4 because I have paired end reads vs forward read fragments alone that match the V4 pipeline
qiime greengenes2 non-v4-16s \
--i-table table_mousemodels.qza \
--i-sequences rep-seqs_mousemodels.qza \
--i-backbone /Users/marlydmejia/Desktop/Patras_Lab/Proposals/Manuscripts/Mine/2022_HMB_characterization/16S_analyses_complete/2022.10.backbone.full-length.fna.qza \
--o-mapped-table table_mousemodels_gg2.qza \
--o-representatives rep_seqs_mousemodels_gg2.qza
#Saved FeatureTable[Frequency] to: table_mousemodels_gg2.qza
#Saved FeatureData[Sequence] to: rep_seqs_mousemodels_gg2.qza

qiime greengenes2 taxonomy-from-table \
--i-reference-taxonomy /Users/marlydmejia/Desktop/Patras_Lab/Proposals/Manuscripts/Mine/2022_HMB_characterization/16S_analyses_complete/2022.10.taxonomy.md5.nwk.qza \
--i-table table_mousemodels_gg2.qza \
--o-classification table_mousemodels_gg2.tabletaxonomymd5.qza
#Saved FeatureData[Taxonomy] to: mergedstudy.gg2.taxonomy.qza

##EXPORTING##
qiime tools export \
--input-path table_mousemodels_gg2.tabletaxonomymd5.qza \
--output-path exported/table_mousemodels_gg2.tabletaxonomymd5

qiime tools export \
--input-path table_mousemodels_gg2.qza \
--output-path exported/table_mousemodels_gg2

#OVERALL peek into table to see what taxa are in blanks and need to be removed
biom convert -i exported/table_mousemodels_gg2/feature-table.biom -o exported/table_mousemodels_gg2/OTU_table_gg2.txt --to-tsv --header-key taxonomy

#If wanted for ATIMA or something else
#biom convert -i exported/table_mousemodels_gg2/OTU_table_gg2_taxatable.txt -o exported/table_mousemodels_gg2/OTU_feattable_gg2TAXA_json.biom --table-type="OTU table" --to-json --process-obs-metadata taxonomy

qiime tools export \
--input-path rep_seqs_mousemodels_gg2.qza \
--output-path exported/rep_seqs_mousemodels_gg2-seqs

qiime feature-table tabulate-seqs \
--i-data rep_seqs_mousemodels_gg2.qza \
--o-visualization Visualization/rep_seqs_mousemodels_gg2.qzv

qiime metadata tabulate \
--m-input-file table_mousemodels_gg2.tabletaxonomymd5.qza \
--o-visualization Visualization/mousemodels_gg2.tabletaxonomymd5.qza


########## FILTER by min samples ##########
#filter table for feat IDs that appear with at least 4 reads in total samples (based on orig gg2 feattable). Then will proceed to add taxonomic names
#selected 4 because that means it would have met a cutoff of 2 amplifications if only in one samples... will see how it fares... removes 101 ASVs
qiime feature-table filter-features \
--i-table table_mousemodels_gg2.qza \
--p-min-frequency 4 \
--o-filtered-table featfreqfilt-table_mousemodels_gg2.qza

#export filtered table
qiime tools export \
--input-path featfreqfilt-table_mousemodels_gg2.qza \
--output-path exported/featfreqfilt-table_mousemodels_gg2

biom convert -i exported/featfreqfilt-table_mousemodels_gg2/feature-table.biom -o exported/featfreqfilt-table_mousemodels_gg2/feat_table.txt --to-tsv --header-key taxonomy

qiime feature-table filter-features \
--i-table featfreqfilt-table_mousemodels_gg2.qza \
--p-min-samples 2 \
--o-filtered-table featfreqfullfilt-table_mousemodels_gg2.qza

#export filtered table
qiime tools export \
--input-path featfreqfullfilt-table_mousemodels_gg2.qza \
--output-path exported/featfreqfullfilt-table_mousemodels_gg2

biom convert -i exported/featfreqfullfilt-table_mousemodels_gg2/feature-table.biom -o exported/featfreqfullfilt-table_mousemodels_gg2/feat_table.txt --to-tsv --header-key taxonomy

qiime feature-table relative-frequency \
--i-table featfreqfullfilt-table_mousemodels_gg2.qza \
--o-relative-frequency-table featfreqfullfilt-relfreq_mousemodels_gg2.qza
qiime tools export \
--input-path featfreqfullfilt-relfreq_mousemodels_gg2.qza \
--output-path exported/featfreqfullfilt-relfreq_mousemodels_gg2

biom convert -i exported/featfreqfullfilt-relfreq_mousemodels_gg2/feature-table.biom -o exported/featfreqfullfilt-relfreq_mousemodels_gg2/feat_table.txt --to-tsv --header-key taxonomy


#------------------------------------------------------------------------------------------------------------------------------------------------------------

%%%%%%%%%%%%%%%%%%%%%%%%%% R studio %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  
######### FILTER OUT CONTAMINANTS USING DECONTAM #########
  
## ----loadPS----------------------------------------------------------------
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("phyloseq")
library(phyloseq); packageVersion("phyloseq")
"1.50.0"

library(ggplot2); packageVersion("ggplot2")
"3.5.1"

if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("decontam")
library(decontam); packageVersion("decontam")
"1.26.0"

setwd("~")
#upload the matrix into phyloseq format
#transpose feat table and change first col title to "sample_name"
#Go in and add prefix "ID_" to all feature ID names in the taxonomy file and in the OTU tables if any start with numbers. This way they can be matched later for taxa removal or merging
#feature table read with feature IDs and not taxonomy names
#phyloseq converts "-" to periods, so need to replace characters in original Taxonomy_IDs file prior to import - also to match
#make sure "taxonomy" column (now last row) is deleted
#add col in metadata "Sample_or_Control" and indicate Control or True Sample
tFeatureTable <- read.csv("/Users/marlydmejia/Library/CloudStorage/OneDrive-BaylorCollegeofMedicine/Desktop\ Documents-\ Patras\ Lab/Proposals/Manuscripts/Mine/2024_Microbiota_on_pathogen_immunity/seqcoast/exported/featfreqfullfilt-table_mousemodels_gg2/OTU_table_matrix.csv", header=TRUE, sep = ",", row.names="sample_name")
metadata_BC <- read.csv("/Users/marlydmejia/Library/CloudStorage/OneDrive-BaylorCollegeofMedicine/Desktop\ Documents-\ Patras\ Lab/Proposals/Manuscripts/Mine/2024_Microbiota_on_pathogen_immunity/seqcoast/Metadata_temp_basic.csv", header=TRUE, sep = ",", row.names="sample_name")
taxonomy <- read.csv("/Users/marlydmejia/Library/CloudStorage/OneDrive-BaylorCollegeofMedicine/Desktop\ Documents-\ Patras\ Lab/Proposals/Manuscripts/Mine/2024_Microbiota_on_pathogen_immunity/seqcoast/exported/table_mousemodels_gg2.tabletaxonomymd5/taxonomy_modified.csv", header=TRUE, sep = ",", row.names="Feature_ID")

#create directory "Decontam_process"
dir.create("/Users/marlydmejia/Library/CloudStorage/OneDrive-BaylorCollegeofMedicine/Desktop\ Documents-\ Patras\ Lab/Proposals/Manuscripts/Mine/2024_Microbiota_on_pathogen_immunity/seqcoast/Decontam_Process")
setwd("/Users/marlydmejia/Library/CloudStorage/OneDrive-BaylorCollegeofMedicine/Desktop\ Documents-\ Patras\ Lab/Proposals/Manuscripts/Mine/2024_Microbiota_on_pathogen_immunity/seqcoast/Decontam_process")
cd ..dir.create("decontam_items_final")
setwd("/Users/marlydmejia/Library/CloudStorage/OneDrive-BaylorCollegeofMedicine/Desktop\ Documents-\ Patras\ Lab/Proposals/Manuscripts/Mine/2024_Microbiota_on_pathogen_immunity/seqcoast/Decontam_process/decontam_items_final")
OTUmatrixfilt = phyloseq(otu_table(tFeatureTable,taxa_are_rows = FALSE), sample_data(metadata_BC))
OTUmatrixdecontam = phyloseq(otu_table(tFeatureTable,taxa_are_rows = FALSE))


## ----see-meta-table--------------------------------------------------------
head(sample_data(OTUmatrixfilt))
quartz()

dffilt <- as.data.frame(sample_data(OTUmatrixfilt)) # Put sample_data into a ggplot-friendly data.frame
dffilt$LibrarySize <- sample_sums(OTUmatrixfilt)
dffilt <- dffilt[order(dffilt$LibrarySize),]
dffilt$Index <- seq(nrow(dffilt))
ggplot(data=dffilt, aes(x=Index, y=LibrarySize, color=Sample_or_Control)) + geom_point()


sample_data(OTUmatrixfilt)$is.neg <- sample_data(OTUmatrixfilt)$Sample_or_Control == "Control"
# Make phyloseq object of presence-absence in negative controls and true samples
OTUmatrixfilt.pa <- transform_sample_counts(OTUmatrixfilt, function(abund) 1*(abund>0))
OTUmatrixfilt.pa.neg <- prune_samples(sample_data(OTUmatrixfilt.pa)$Sample_or_Control == "Control", OTUmatrixfilt.pa)
OTUmatrixfilt.pa.pos <- prune_samples(sample_data(OTUmatrixfilt.pa)$Sample_or_Control == "True Sample", OTUmatrixfilt.pa)


## ----prevalence (0.1?)------------------------------------------------------------
contamdffilt.prev <- isContaminant(OTUmatrixfilt, method="prevalence", neg="is.neg")
table(contamdffilt.prev$contaminant)
head(which(contamdffilt.prev$contaminant))
# Make data.frame of prevalence in positive and negative samples
dffilt.pa <- data.frame(pa.pos=taxa_sums(OTUmatrixfilt.pa.pos), pa.neg=taxa_sums(OTUmatrixfilt.pa.neg),
                              contaminant=contamdffilt.prev$contaminant)
ggplot(data=dffilt.pa, aes(x=pa.neg, y=pa.pos, color=contaminant)) + geom_point() +
  xlab("Prevalence (Negative Controls)") + ylab("Prevalence (True Samples)")

#withbatch
contamdffilt.prev01b <- isContaminant(OTUmatrixfilt, method="prevalence", neg="is.neg", threshold=0.1, batch= "Batch", batch.combine = "minimum")
table(contamdffilt.prev01b$contaminant)
dffilt01b.pa <- data.frame(pa.pos=taxa_sums(OTUmatrixfilt.pa.pos), pa.neg=taxa_sums(OTUmatrixfilt.pa.neg),
                                contaminant=contamdffilt.prev01b$contaminant)
ggplot(data=dffilt01b.pa, aes(x=pa.neg, y=pa.pos, color=contaminant)) + geom_point() +
  xlab("Prevalence (Negative Controls threshold 0.1b)") + ylab("Prevalence (True Samples)")

## ----see-prev-.2-----------------------------------------------------------
contamdffilt.prev02 <- isContaminant(OTUmatrixfilt, method="prevalence", neg="is.neg", threshold=0.2, batch= "Batch", batch.combine = "minimum")
table(contamdffilt.prev02$contaminant)
dffilt02.pa <- data.frame(pa.pos=taxa_sums(OTUmatrixfilt.pa.pos), pa.neg=taxa_sums(OTUmatrixfilt.pa.neg),
                                contaminant=contamdffilt.prev02$contaminant)
ggplot(data=dffilt02.pa, aes(x=pa.neg, y=pa.pos, color=contaminant)) + geom_point() +
  xlab("Prevalence (Negative Controls threshold 0.2)") + ylab("Prevalence (True Samples)")

## ----see-prev-.3-----------------------------------------------------------
contamdffilt.prev03 <- isContaminant(OTUmatrixfilt, method="prevalence", neg="is.neg", threshold=0.3, batch= "Batch", batch.combine = "minimum")
table(contamdffilt.prev03$contaminant)
dffilt03.pa <- data.frame(pa.pos=taxa_sums(OTUmatrixfilt.pa.pos), pa.neg=taxa_sums(OTUmatrixfilt.pa.neg),
                                contaminant=contamdffilt.prev03$contaminant)
ggplot(data=dffilt03.pa, aes(x=pa.neg, y=pa.pos, color=contaminant)) + geom_point() +
  xlab("Prevalence (Negative Controls threshold 0.3)") + ylab("Prevalence (True Samples)")

## ----see-prev-.4-----------------------------------------------------------
contamdffilt.prev04 <- isContaminant(OTUmatrixfilt, method="prevalence", neg="is.neg", threshold=0.4, batch= "Batch", batch.combine = "minimum")
table(contamdffilt.prev04$contaminant)
dffilt04.pa <- data.frame(pa.pos=taxa_sums(OTUmatrixfilt.pa.pos), pa.neg=taxa_sums(OTUmatrixfilt.pa.neg),
                                contaminant=contamdffilt.prev04$contaminant)
ggplot(data=dffilt04.pa, aes(x=pa.neg, y=pa.pos, color=contaminant)) + geom_point() +
  xlab("Prevalence (Negative Controls threshold 0.4)") + ylab("Prevalence (True Samples)")

## ----see-prev-.45-----------------------------------------------------------
contamdffilt.prev04_5 <- isContaminant(OTUmatrixfilt, method="prevalence", neg="is.neg", threshold=0.45, batch= "Batch", batch.combine = "minimum")
table(contamdffilt.prev04_5$contaminant)
dffilt04_5.pa <- data.frame(pa.pos=taxa_sums(OTUmatrixfilt.pa.pos), pa.neg=taxa_sums(OTUmatrixfilt.pa.neg),
                                  contaminant=contamdffilt.prev04_5$contaminant)
ggplot(data=dffilt04_5.pa, aes(x=pa.neg, y=pa.pos, color=contaminant)) + geom_point() +
  xlab("Prevalence (Negative Controls threshold 0.45)") + ylab("Prevalence (True Samples)")

## ----prevalence-.5---------------------------------------------------------
contamdffilt.prev05 <- isContaminant(OTUmatrixfilt, method="prevalence", neg="is.neg", threshold=0.5, batch= "Batch", batch.combine = "minimum")
table(contamdffilt.prev05$contaminant)
dffilt05.pa <- data.frame(pa.pos=taxa_sums(OTUmatrixfilt.pa.pos), pa.neg=taxa_sums(OTUmatrixfilt.pa.neg),
                                  contaminant=contamdffilt.prev05$contaminant)
ggplot(data=dffilt05.pa, aes(x=pa.neg, y=pa.pos, color=contaminant)) + geom_point() +
  xlab("Prevalence (Negative Controls threshold 0.5)") + ylab("Prevalence (True Samples)")


## ----prevalence-.05---------------------------------------------------------
contamdffilt.prev005 <- isContaminant(OTUmatrixfilt, method="prevalence", neg="is.neg", threshold=0.05, batch= "Batch", batch.combine = "minimum")
table(contamdffilt.prev005$contaminant)
dffilt005.pa <- data.frame(pa.pos=taxa_sums(OTUmatrixfilt.pa.pos), pa.neg=taxa_sums(OTUmatrixfilt.pa.neg),
                          contaminant=contamdffilt.prev005$contaminant)
ggplot(data=dffilt005.pa, aes(x=pa.neg, y=pa.pos, color=contaminant)) + geom_point() +
  xlab("Prevalence (Negative Controls threshold 0.05)") + ylab("Prevalence (True Samples)")


write.csv(contamdffilt.prev01b,"contamdffilt.prev01b.csv", row.names = TRUE)
write.csv(contamdffilt.prev,"contamdffilt.prev01.csv", row.names = TRUE)
write.csv(contamdffilt.prev02,"contamdffilt.prev02.csv", row.names = TRUE)
write.csv(contamdffilt.prev03,"contamdffilt.prev03.csv", row.names = TRUE)
write.csv(contamdffilt.prev04,"contamdffilt.prev04.csv", row.names = TRUE)
write.csv(contamdffilt.prev04_5,"contamdffilt.prev04_5.csv", row.names = TRUE)
write.csv(contamdffilt.prev05,"contamdffilt.prev05.csv", row.names = TRUE)
write.csv(contamdffilt.prev005,"contamdffilt.prev005.csv", row.names = TRUE)

write.csv(dffilt01b.pa,"dffilt01b.pa.csv", row.names = TRUE)
write.csv(dffilt.pa,"dffilt01.pa.csv", row.names = TRUE)
write.csv(dffilt02.pa,"dffilt02.pa.csv", row.names = TRUE)
write.csv(dffilt03.pa,"dffilt03.pa.csv", row.names = TRUE)
write.csv(dffilt04.pa,"dffilt04.pa.csv", row.names = TRUE)
write.csv(dffilt04_5.pa,"dffilt04_5.pa.csv", row.names = TRUE)
write.csv(dffilt05.pa,"dffilt05.pa.csv", row.names = TRUE)
write.csv(dffilt005.pa,"dffilt005.pa.csv", row.names = TRUE)



#combine above tables to match everything by Feature ID
taxa_dffilt05 <- merge(dffilt05.pa, taxonomy, by= 'row.names')
colnames(taxa_dffilt05)[1] <- "Feature_ID"
taxa_contam05 <- merge(contamdffilt.prev05, taxonomy, by= 'row.names')
colnames(taxa_contam05)[1] <- "Feature_ID"
taxa_contam_dffilt05 <- merge(taxa_dffilt05, taxa_contam05, by= 'Feature_ID')
write.csv(taxa_contam_dffilt05,"taxa_contam_dffilt05.csv", row.names = FALSE)

taxa_dffilt04_5 <- merge(dffilt04_5.pa, taxonomy, by= 'row.names')
colnames(taxa_dffilt04_5)[1] <- "Feature_ID"
taxa_contam04_5 <- merge(contamdffilt.prev04_5, taxonomy, by= 'row.names')
colnames(taxa_contam04_5)[1] <- "Feature_ID"
taxa_contam_dffilt04_5 <- merge(taxa_dffilt04_5, taxa_contam04_5, by= 'Feature_ID')
write.csv(taxa_contam_dffilt04_5,"taxa_contam_dffilt04_5.csv", row.names = FALSE)

taxa_dffilt04 <- merge(dffilt04.pa, taxonomy, by= 'row.names')
colnames(taxa_dffilt04)[1] <- "Feature_ID"
taxa_contam04 <- merge(contamdffilt.prev04, taxonomy, by= 'row.names')
colnames(taxa_contam04)[1] <- "Feature_ID"
taxa_contam_dffilt04 <- merge(taxa_dffilt04, taxa_contam04, by= 'Feature_ID')
write.csv(taxa_contam_dffilt04,"taxa_contam_dffilt04.csv", row.names = FALSE)

taxa_dffilt03 <- merge(dffilt03.pa, taxonomy, by= 'row.names')
colnames(taxa_dffilt03)[1] <- "Feature_ID"
taxa_contam03 <- merge(contamdffilt.prev03, taxonomy, by= 'row.names')
colnames(taxa_contam03)[1] <- "Feature_ID"
taxa_contam_dffilt03 <- merge(taxa_dffilt03, taxa_contam03, by= 'Feature_ID')
write.csv(taxa_contam_dffilt03,"taxa_contam_dffilt03.csv", row.names = FALSE)

taxa_dffilt02 <- merge(dffilt02.pa, taxonomy, by= 'row.names')
colnames(taxa_dffilt02)[1] <- "Feature_ID"
taxa_contam02 <- merge(contamdffilt.prev02, taxonomy, by= 'row.names')
colnames(taxa_contam02)[1] <- "Feature_ID"
taxa_contam_dffilt02 <- merge(taxa_dffilt02, taxa_contam02, by= 'Feature_ID')
write.csv(taxa_contam_dffilt02,"taxa_contam_dffilt02.csv", row.names = FALSE)

taxa_dffilt <- merge(dffilt.pa, taxonomy, by= 'row.names')
colnames(taxa_dffilt)[1] <- "Feature_ID"
taxa_contam <- merge(contamdffilt.prev, taxonomy, by= 'row.names')
colnames(taxa_contam)[1] <- "Feature_ID"
taxa_contam_dffilt <- merge(taxa_dffilt, taxa_contam, by= 'Feature_ID')
write.csv(taxa_contam_dffilt,"taxa_contam_dffilt.csv", row.names = FALSE)

taxa_dffilt01b <- merge(dffilt01b.pa, taxonomy, by= 'row.names')
colnames(taxa_dffilt01b)[1] <- "Feature_ID"
taxa_contam01b <- merge(contamdffilt.prev01b, taxonomy, by= 'row.names')
colnames(taxa_contam01b)[1] <- "Feature_ID"
taxa_contam_dffilt01b <- merge(taxa_dffilt01b, taxa_contam01b, by= 'Feature_ID')
write.csv(taxa_contam_dffilt01b,"taxa_contam_dffilt01b.csv", row.names = FALSE)

taxa_dffilt005 <- merge(dffilt005.pa, taxonomy, by= 'row.names')
colnames(taxa_dffilt005)[1] <- "Feature_ID"
taxa_contam005 <- merge(contamdffilt.prev005, taxonomy, by= 'row.names')
colnames(taxa_contam005)[1] <- "Feature_ID"
taxa_contam_dffilt005 <- merge(taxa_dffilt005, taxa_contam005, by= 'Feature_ID')
write.csv(taxa_contam_dffilt005,"taxa_contam_dffilt005.csv", row.names = FALSE)


#manually removing rows of decontam-flagged taxa in the txt file created as export from filtered qza (note which were retained despite being called contaminants)
#also, taxonomy uploaded where '-' became '_' so not understood is uploaded back to qiime2
#V0U taxa needs to be removed since not on phylogenetic tree!!!!
  


%%%%%%%%%%%%%%%%%%%%%%%%%% Qiime2 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
########## FILTER OUT SPECIFIC TAXA ###########
cd /Users/marlydmejia/Library/CloudStorage/OneDrive-BaylorCollegeofMedicine/Desktop\ Documents-\ Patras\ Lab/Proposals/Manuscripts/Mine/2024_Microbiota_on_pathogen_immunity/seqcoast
#should still be here but just in case you have to find your way back

#Convert to qza file
biom convert -i Decontam_Process/decontam_items_final/OTU_taxatable_gg2_decontam_use_KP.txt -o Decontam_Process/decontam_items_final/OTU_table_gg2_decontam.biom --table-type="OTU table" --to-json --header-key taxonomy
    
qiime tools import \
--input-path Decontam_Process/decontam_items_final/OTU_table_gg2_decontam.biom \
--type 'FeatureTable[Frequency]' \
--input-format BIOMV100Format \
--output-path Decontam_Process/OTU_table_gg2_decontam.qza

qiime feature-table filter-samples \
--i-table Decontam_Process/OTU_table_gg2_decontam.qza \
--m-metadata-file samples_to_keep_mouseVSP.txt \
--o-filtered-table Decontam_Process/decontam_items_final/filtered_OTU_filtdecontam.qza

#back to making working feature table
qiime feature-table summarize \
--i-table Decontam_Process/decontam_items_final/filtered_OTU_filtdecontam.qza \
--o-visualization Visualization/decontam_table_mousemodels_gg2.qzv \
--m-sample-metadata-file metadata_combinedmouse_VSP.txt

qiime tools export \
--input-path /Users/marlydmejia/Desktop/Patras_Lab/Proposals/Manuscripts/Mine/2022_HMB_characterization/16S_analyses_complete/2022.10.phylogeny.md5.nwk.qza \
--output-path exported/rooted-tree_mergedstudy
#Exported 2022.10.phylogeny.md5.md5.qza as NewickDirectoryFormat to directory exported/rooted-tree_mergestudy

qiime feature-table relative-frequency \
--i-table Decontam_Process/decontam_items_final/filtered_OTU_filtdecontam.qza \
--o-relative-frequency-table Decontam_Process/decontam_items_final/filtered_relfreq_filtdecontam.qza
qiime tools export \
--input-path Decontam_Process/decontam_items_final/filtered_relfreq_filtdecontam.qza \
--output-path exported/filtered_relfreq_filtdecontam

biom convert -i exported/filtered_relfreq_filtdecontam/feature-table.biom -o exported/filtered_relfreq_filtdecontam/feat_table.txt --to-tsv --header-key taxonomy

#troubleshooting rarefaction depth on alpha diversity if desired_ Marlyd doesn't like rarefaction but this helps justify if some patterns are retained
"qiime diversity alpha-rarefaction \
--i-table Decontam_Process/decontam_items_final/filtered_OTU_filtdecontam.qza \
--i-phylogeny /Users/marlydmejia/Desktop/Patras_Lab/Proposals/Manuscripts/Mine/2022_HMB_characterization/16S_analyses_complete/2022.10.phylogeny.md5.nwk.qza \
--p-max-depth 200000 \
--p-metrics 'observed_features' \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--p-min-depth 5 \
--p-steps 100 \
--p-iterations 50 \
--o-visualization Visualization/JK_otus_max_allseq.qzv \

qiime diversity alpha-rarefaction \
--i-table Decontam_Process/decontam_items_final/filtered_OTU_filtdecontam.qza \
--i-phylogeny /Users/marlydmejia/Desktop/Patras_Lab/Proposals/Manuscripts/Mine/2022_HMB_characterization/16S_analyses_complete/2022.10.phylogeny.md5.nwk.qza \
--p-max-depth 200000 \
--p-metrics 'shannon' \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--p-min-depth 5 \
--p-steps 100 \
--p-iterations 50 \
--o-visualization Visualization/JK_shannon_maxallseq.qzv \
"

qiime taxa barplot \
--i-table Decontam_Process/decontam_items_final/filtered_OTU_filtdecontam.qza \
--i-taxonomy table_mousemodels_gg2.tabletaxonomymd5.qza \
--m-metadata-file metadata_combinedmouse_VSP.txt  \
--o-visualization Visualization/mousemodelsfinal_fulltable_barplot

qiime diversity alpha \
--i-table Decontam_Process/decontam_items_final/filtered_OTU_filtdecontam.qza \
--p-metric observed_features \
--o-alpha-diversity Output/mousemodelsfinal_fulltable_alpha_otus
#Saved SampleData[AlphaDiversity] to: subset_GBS/Output/mousemodelsfinal_GBS_alpha_otus.qza
#no longer --p-metric observed_otus because updated qiime2

qiime diversity alpha-group-significance \
--i-alpha-diversity Output/mousemodelsfinal_fulltable_alpha_otus.qza \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--o-visualization Visualization/mousemodelsfinal_full_alpha_otus_usethis
qiime tools export \
--input-path Output/mousemodelsfinal_fulltable_alpha_otus.qza \
--output-path exported/alpha_otus

%%bash -e
qiime diversity alpha \
--i-table Decontam_Process/decontam_items_final/filtered_OTU_filtdecontam.qza \
--p-metric shannon \
--o-alpha-diversity Output/mousemodelsfinal_fulltable_alpha_shannon.qza

%%bash -e
qiime diversity alpha-group-significance \
--i-alpha-diversity Output/mousemodelsfinal_fulltable_alpha_shannon.qza \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--o-visualization Visualization/mousemodelsfinal_full_alpha_shannon_usethis
qiime tools export \
--input-path Output/mousemodelsfinal_fulltable_alpha_shannon.qza \
--output-path exported/alpha_shannon


#pcoa_lines	pcoa_ages	pcoa_generation
qiime diversity beta \
--i-table Decontam_Process/decontam_items_final/filtered_OTU_filtdecontam.qza \
--p-metric braycurtis \
--p-pseudocount 1 \
--p-n-jobs 1 \
--o-distance-matrix Output/mousemodelsfinal_full__BCDmatrix

qiime diversity beta-phylogenetic \
--i-table Decontam_Process/decontam_items_final/filtered_OTU_filtdecontam.qza \
--i-phylogeny /Users/marlydmejia/Desktop/Patras_Lab/Proposals/Manuscripts/Mine/2022_HMB_characterization/16S_analyses_complete/2022.10.phylogeny.md5.nwk.qza \
--p-metric weighted_normalized_unifrac \
--p-variance-adjusted FALSE \
--p-bypass-tips FALSE \
--o-distance-matrix Output/mousemodelsfinal_full__WNUmatrix


#lines
qiime diversity filter-distance-matrix \
--i-distance-matrix  Output/mousemodelsfinal_full__BCDmatrix.qza \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--p-where "pcoa_lines='Yes'" \
--o-filtered-distance-matrix Output/mousemodelsfinal_line_BCDmatrix.qza
#Saved DistanceMatrix to: filtered-distance-matrix.qza
qiime diversity filter-distance-matrix \
--i-distance-matrix  Output/mousemodelsfinal_full__WNUmatrix.qza \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--p-where "pcoa_lines='Yes'" \
--o-filtered-distance-matrix Output/mousemodelsfinal_line_WNUmatrix.qza
#Saved DistanceMatrix to: filtered-distance-matrix.qza
qiime tools export \
--input-path Output/mousemodelsfinal_line_BCDmatrix.qza \
--output-path exported/BCDmatrix_line
qiime tools export \
--input-path Output/mousemodelsfinal_line_WNUmatrix.qza \
--output-path exported/WNUmatrix_line

qiime diversity beta-group-significance \
--i-distance-matrix Output/mousemodelsfinal_line_BCDmatrix.qza \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--m-metadata-column Original \
--p-method permanova \
--p-pairwise True \
--p-permutations 999 \
--o-visualization Visualization/mousemodels_line_bcd_permanova
qiime diversity beta-group-significance \
--i-distance-matrix Output/mousemodelsfinal_line_BCDmatrix.qza \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--m-metadata-column Original \
--p-method permdisp \
--p-pairwise True \
--p-permutations 999 \
--o-visualization Visualization/mousemodels_line_bcd_permdisp

qiime diversity beta-group-significance \
--i-distance-matrix Output/mousemodelsfinal_line_WNUmatrix.qza \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--m-metadata-column Original \
--p-method permanova \
--p-pairwise True \
--p-permutations 999 \
--o-visualization Visualization/mousemodels_line_wnu_permanova
qiime diversity beta-group-significance \
--i-distance-matrix Output/mousemodelsfinal_line_WNUmatrix.qza \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--m-metadata-column Original \
--p-method permdisp \
--p-pairwise True \
--p-permutations 999 \
--o-visualization Visualization/mousemodels_line_wnu_permdisp


#ages
qiime diversity filter-distance-matrix \
--i-distance-matrix  Output/mousemodelsfinal_full__BCDmatrix.qza \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--p-where "pcoa_ages='Yes'" \
--o-filtered-distance-matrix Output/mousemodelsfinal_age_BCDmatrix.qza
#Saved DistanceMatrix to: filtered-distance-matrix.qza
qiime diversity filter-distance-matrix \
--i-distance-matrix  Output/mousemodelsfinal_full__WNUmatrix.qza \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--p-where "pcoa_ages='Yes'" \
--o-filtered-distance-matrix Output/mousemodelsfinal_age_WNUmatrix.qza
#Saved DistanceMatrix to: filtered-distance-matrix.qza

qiime diversity beta-group-significance \
--i-distance-matrix Output/mousemodelsfinal_age_BCDmatrix.qza \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--m-metadata-column Line_F_TP \
--p-method permanova \
--p-pairwise True \
--p-permutations 999 \
--o-visualization Visualization/mousemodels_age_bcd_permanova
qiime diversity beta-group-significance \
--i-distance-matrix Output/mousemodelsfinal_age_BCDmatrix.qza \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--m-metadata-column Line_F_TP \
--p-method permdisp \
--p-pairwise True \
--p-permutations 999 \
--o-visualization Visualization/mousemodels_age_bcd_permdisp

qiime diversity beta-group-significance \
--i-distance-matrix Output/mousemodelsfinal_age_WNUmatrix.qza \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--m-metadata-column Line_F_TP \
--p-method permanova \
--p-pairwise True \
--p-permutations 999 \
--o-visualization Visualization/mousemodels_age_wnu_permanova
qiime diversity beta-group-significance \
--i-distance-matrix Output/mousemodelsfinal_age_WNUmatrix.qza \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--m-metadata-column Line_F_TP \
--p-method permdisp \
--p-pairwise True \
--p-permutations 999 \
--o-visualization Visualization/mousemodels_age_wnu_permdisp


#generations
qiime diversity filter-distance-matrix \
--i-distance-matrix  Output/mousemodelsfinal_full__BCDmatrix.qza \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--p-where "pcoa_generations='Yes'" \
--o-filtered-distance-matrix Output/mousemodelsfinal_gen_BCDmatrix.qza
#Saved DistanceMatrix to: filtered-distance-matrix.qza
qiime diversity filter-distance-matrix \
--i-distance-matrix  Output/mousemodelsfinal_full__WNUmatrix.qza \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--p-where "pcoa_generations='Yes'" \
--o-filtered-distance-matrix Output/mousemodelsfinal_gen_WNUmatrix.qza
#Saved DistanceMatrix to: filtered-distance-matrix.qza

qiime diversity beta-group-significance \
--i-distance-matrix Output/mousemodelsfinal_gen_BCDmatrix.qza \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--m-metadata-column Line_F \
--p-method permanova \
--p-pairwise True \
--p-permutations 999 \
--o-visualization Visualization/mousemodels_gen_bcd_permanova
qiime diversity beta-group-significance \
--i-distance-matrix Output/mousemodelsfinal_gen_BCDmatrix.qza \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--m-metadata-column Line_F \
--p-method permdisp \
--p-pairwise True \
--p-permutations 999 \
--o-visualization Visualization/mousemodels_gen_bcd_permdisp

qiime diversity beta-group-significance \
--i-distance-matrix Output/mousemodelsfinal_gen_WNUmatrix.qza \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--m-metadata-column Line_F \
--p-method permanova \
--p-pairwise True \
--p-permutations 999 \
--o-visualization Visualization/mousemodels_gen_wnu_permanova
qiime diversity beta-group-significance \
--i-distance-matrix Output/mousemodelsfinal_gen_WNUmatrix.qza \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--m-metadata-column Line_F \
--p-method permdisp \
--p-pairwise True \
--p-permutations 999 \
--o-visualization Visualization/mousemodels_gen_wnu_permdisp



%%bash -e
qiime diversity pcoa \
--i-distance-matrix Output/mousemodelsfinal_line_BCDmatrix.qza \
--p-number-of-dimensions 3 \
--o-pcoa Output/mousemodelsfinal_line_PCoA_BCD
qiime emperor plot \
--i-pcoa Output/mousemodelsfinal_line_PCoA_BCD.qza \
--m-metadata-file metadata_combinedmouse_line.txt \
--p-ignore-missing-samples TRUE \
--o-visualization Visualization/mousemodelsfinal_line_PCoA_BCD
qiime feature-table filter-samples \
--i-table Decontam_Process/decontam_items_final/filtered_relfreq_filtdecontam.qza \
--m-metadata-file metadata_combinedmouse_line.txt \
--o-filtered-table Decontam_Process/decontam_items_final/filtered_relfreq_line_filtdecontam.qza
qiime diversity pcoa-biplot \
--i-pcoa Output/mousemodelsfinal_line_PCoA_BCD.qza \
--i-features Decontam_Process/decontam_items_final/filtered_relfreq_line_filtdecontam.qza \
--o-biplot Output/mousemodelsfinal_line_pcoa_BCD_biplot
qiime emperor biplot \
--i-biplot Output/mousemodelsfinal_line_pcoa_BCD_biplot.qza \
--m-sample-metadata-file metadata_combinedmouse_VSP.txt \
--m-feature-metadata-file table_mousemodels_gg2.tabletaxonomymd5.qza \
--o-visualization Visualization/mousemodelsfinal_line_pcoaBCD_biplot

qiime diversity pcoa \
--i-distance-matrix Output/mousemodelsfinal_line_WNUmatrix.qza \
--p-number-of-dimensions 3 \
--o-pcoa Output/mousemodelsfinal_line_PCoA_WNU
qiime emperor plot \
--i-pcoa Output/mousemodelsfinal_line_PCoA_WNU.qza \
--m-metadata-file metadata_combinedmouse_line.txt \
--p-ignore-missing-samples TRUE \
--o-visualization Visualization/mousemodelsfinal_line_PCoA_WNU
qiime feature-table filter-samples \
--i-table Decontam_Process/decontam_items_final/filtered_relfreq_filtdecontam.qza \
--m-metadata-file metadata_combinedmouse_line.txt \
--o-filtered-table Decontam_Process/decontam_items_final/filtered_relfreq_line_filtdecontam.qza
qiime diversity pcoa-biplot \
--i-pcoa Output/mousemodelsfinal_line_PCoA_WNU.qza \
--i-features Decontam_Process/decontam_items_final/filtered_relfreq_line_filtdecontam.qza \
--o-biplot Output/mousemodelsfinal_line_pcoa_WNU_biplot.qza
qiime emperor biplot \
--i-biplot Output/mousemodelsfinal_line_pcoa_WNU_biplot.qza \
--m-sample-metadata-file metadata_combinedmouse_VSP.txt \
--m-feature-metadata-file table_mousemodels_gg2.tabletaxonomymd5.qza \
--o-visualization Visualization/mousemodelsfinal_line_pcoaWNU_biplot



######## CONTINUE DIVERSITY ANALYSES BELOW ###############
qiime feature-table filter-samples \
--i-table Decontam_Process/decontam_items_final/filtered_OTU_filtdecontam.qza \
--m-metadata-file samples_to_keep_mouseHVMLABBR.txt \
--o-filtered-table Output/filtered_OTU_filtdecontam_HVMLABBR.qza

qiime longitudinal feature-volatility \
--i-table Output/filtered_OTU_filtdecontam_HVMLABBR.qza \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--p-state-column tp \
--p-individual-id-column mouse_origid \
--p-n-estimators 50 \
--output-dir Output/feature_volatility

qiime feature-table filter-samples \
--i-table Decontam_Process/decontam_items_final/filtered_OTU_filtdecontam.qza \
--m-metadata-file samples_to_keep_mouseHVMGBS.txt \
--o-filtered-table Output/filtered_OTU_filtdecontam_HVMGBS.qza

qiime longitudinal feature-volatility \
--i-table Output/filtered_OTU_filtdecontam_HVMGBS.qza \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--p-state-column tp \
--p-individual-id-column mouse_origid \
--p-n-estimators 50 \
--output-dir Output/feature_volatility_GBSHVM


qiime feature-table filter-samples \
--i-table Decontam_Process/decontam_items_final/filtered_OTU_filtdecontam.qza \
--m-metadata-file samples_to_keep_mouseAIGHmock.txt \
--o-filtered-table Output/filtered_OTU_filtdecontam_AIGHmock.qza
qiime longitudinal feature-volatility \
--i-table Output/filtered_OTU_filtdecontam_AIGHmock.qza \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--p-state-column tp \
--p-individual-id-column mouse_origid \
--p-n-estimators 50 \
--output-dir Output/feature_volatility_AIGHmock

qiime feature-table filter-samples \
--i-table Decontam_Process/decontam_items_final/filtered_OTU_filtdecontam.qza \
--m-metadata-file samples_to_keep_mouseAIGHGBS.txt \
--o-filtered-table Output/filtered_OTU_filtdecontam_AIGHGBS.qza
qiime longitudinal feature-volatility \
--i-table Output/filtered_OTU_filtdecontam_AIGHGBS.qza \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--p-state-column tp \
--p-individual-id-column mouse_origid \
--p-n-estimators 50 \
--output-dir Output/feature_volatility_AIGHGBS

qiime feature-table filter-samples \
--i-table Decontam_Process/decontam_items_final/filtered_OTU_filtdecontam.qza \
--m-metadata-file samples_to_keep_mouseAIGHLcrips.txt \
--o-filtered-table Output/filtered_OTU_filtdecontam_AIGHLcrips.qza
qiime longitudinal feature-volatility \
--i-table Output/filtered_OTU_filtdecontam_AIGHLcrips.qza \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--p-state-column tp \
--p-individual-id-column mouse_origid \
--p-n-estimators 50 \
--output-dir Output/feature_volatility_AIGHLcrisp

qiime feature-table filter-samples \
--i-table Decontam_Process/decontam_items_final/filtered_OTU_filtdecontam.qza \
--m-metadata-file samples_to_keep_mouseAIGHPbivia.txt \
--o-filtered-table Output/filtered_OTU_filtdecontam_AIGHPbivia.qza
qiime longitudinal feature-volatility \
--i-table Output/filtered_OTU_filtdecontam_AIGHPbivia.qza \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--p-state-column tp \
--p-individual-id-column mouse_origid \
--p-n-estimators 50 \
--output-dir Output/feature_volatility_AIGHPbivia

qiime feature-table filter-samples \
--i-table Decontam_Process/decontam_items_final/filtered_OTU_filtdecontam.qza \
--m-metadata-file samples_to_keep_mouseAIGH.txt \
--o-filtered-table Output/filtered_OTU_filtdecontam_AIGH.qza
qiime longitudinal feature-volatility \
--i-table Output/filtered_OTU_filtdecontam_AIGH.qza \
--m-metadata-file samples_to_keep_mouseAIGH.txt \
--p-state-column tp \
--p-individual-id-column mouse_origid \
--p-n-estimators 50 \
--output-dir Output/feature_volatility_AIGH



qiime taxa collapse \
--i-table Decontam_Process/decontam_items_final/filtered_OTU_filtdecontam.qza \
--i-taxonomy table_mousemodels_gg2.tabletaxonomymd5.qza \
--p-level 7 \
--o-collapsed-table Output/Species_table.qza

qiime feature-table filter-samples \
--i-table Output/Species_table.qza \
--m-metadata-file samples_to_keep_mouseAIGHmock.txt \
--o-filtered-table Output/filtered_OTU_filtdecontam_AIGHmock_sp.qza
qiime longitudinal feature-volatility \
--i-table Output/filtered_OTU_filtdecontam_AIGHmock_sp.qza \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--p-state-column tp \
--p-individual-id-column mouse_origid \
--p-n-estimators 50 \
--output-dir Output/feature_volatility_AIGHmock_sp

qiime feature-table filter-samples \
--i-table Output/Species_table.qza \
--m-metadata-file samples_to_keep_mouseAIGHGBS.txt \
--o-filtered-table Output/filtered_OTU_filtdecontam_AIGHGBS_sp.qza
qiime longitudinal feature-volatility \
--i-table Output/filtered_OTU_filtdecontam_AIGHGBS_sp.qza \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--p-state-column tp \
--p-individual-id-column mouse_origid \
--p-n-estimators 50 \
--output-dir Output/feature_volatility_AIGHGBS_sp

qiime feature-table filter-samples \
--i-table Output/Species_table.qza \
--m-metadata-file samples_to_keep_mouseAIGHLcrisp.txt \
--o-filtered-table Output/filtered_OTU_filtdecontam_AIGHLcrisp_sp.qza
qiime longitudinal feature-volatility \
--i-table Output/filtered_OTU_filtdecontam_AIGHLcrisp_sp.qza \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--p-state-column tp \
--p-individual-id-column mouse_origid \
--p-n-estimators 50 \
--output-dir Output/feature_volatility_AIGHLcrisp_sp

qiime feature-table filter-samples \
--i-table Output/Species_table.qza \
--m-metadata-file samples_to_keep_mouseAIGHPbivia.txt \
--o-filtered-table Output/filtered_OTU_filtdecontam_AIGHPbivia_sp.qza
qiime longitudinal feature-volatility \
--i-table Output/filtered_OTU_filtdecontam_AIGHPbivia_sp.qza \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--p-state-column tp \
--p-individual-id-column mouse_origid \
--p-n-estimators 50 \
--output-dir Output/feature_volatility_AIGHPbivia_sp











#paired aged examples, D0 to A0, and GF to ABBR
qiime diversity filter-distance-matrix \
--i-distance-matrix Output/mousemodelsfinal_full__BCDmatrix.qza \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--p-where "paired_samples ='Yes'" \
--o-filtered-distance-matrix Output/mousemodelsfinal_pairedTP_BCDmatrix.qza
#Saved DistanceMatrix to: filtered-distance-matrix.qza
#paired version of determining distances
qiime longitudinal first-distances \
--i-distance-matrix Output/mousemodelsfinal_pairedTP_BCDmatrix.qza \
--m-metadata-file metadata_combinedmouse_VSP_pairedvagTP.txt \
--p-state-column tp \
--p-individual-id-column mouse_origid \
--p-replicate-handling error \
--o-first-distances Output/mousemodelsfinal_TP_BC_FirstDistances
#Saved SampleData[FirstDifferences] to: _BC_FirstDistances.qza
qiime tools export \
--input-path Output/mousemodelsfinal_TP_BC_FirstDistances.qza \
--output-path exported/mousemodelsfinal_TP_BC_FirstDistances



qiime diversity filter-distance-matrix \
--i-distance-matrix Output/mousemodelsfinal_TP_BCDmatrix.qza \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--p-where "paired_samples ='Yes_fecal'" \
--o-filtered-distance-matrix Output/mousemodelsfinal_pairedTP_fecal_BCDmatrix.qza
#Saved DistanceMatrix to: filtered-distance-matrix.qza

#paired version of determining distances
qiime longitudinal first-distances \
--i-distance-matrix Output/mousemodelsfinal_pairedTP_fecal_BCDmatrix.qza \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--p-state-column tp \
--p-individual-id-column mouse_origid \
--p-replicate-handling error \
--o-first-distances Output/mousemodelsfinal_TPfecal_BC_FirstDistances


qiime diversity filter-distance-matrix \
--i-distance-matrix Output/mousemodelsfinal_age_BCDmatrix.qza \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--p-where "Infections ='Yes'" \
--o-filtered-distance-matrix Output/mousemodelsfinal_pairedages_BCDmatrix.qza.qza
#Saved DistanceMatrix to: filtered-distance-matrix.qza

#paired version of determining distances
qiime longitudinal first-distances \
--i-distance-matrix Output/mousemodelsfinal_line_BCDmatrix.qza \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--p-state-column Timepoint \
--p-individual-id-column mouse_origid \
--p-replicate-handling error \
--o-first-distances Output/mousemodelsfinal_Age_BC_FirstDistances 
#Saved SampleData[FirstDifferences] to: _BC_FirstDistances.qza



















#aerobic conditions, transfer
qiime feature-table filter-samples \
--i-table Decontam_Process/decontam_items_final/filtered_relfreq_filtdecontam.qza \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--p-where "[paired_samples]='Yes'" \
--o-filtered-table Output/relfreq_filtdecontam_pairsages.qza

qiime longitudinal volatility \
--i-table Output/relfreq_filtdecontam_transfer.qza \
--m-metadata-file metadata_combinedmouse_VSP.txt \
--m-metadata-file Output/mousemodelsfinal_GBS_mousemodelsfinal_GBS_alpha_shannon.qza \
--p-default-metric shannon_entropy \
--p-default-group-column CST_char \
--p-state-column tp_days \
--p-individual-id-column mouse_origid \
--o-visualization subset_GBS/Visualization/shannon_GBSvolatility.qzv

qiime feature-table filter-samples \
--i-table Decontam_Process/decontam_items_final/filtered_relfreq_filtdecontam.qza \
--m-metadata-file samples-to-keep-GBSvolatility.txt \
--o-filtered-table Output/mousemodels_GBSvolatility_feattable.qza

qiime longitudinal feature-volatility \
--i-table subset_GBS/mousemodels_GBSvolatility_feattable.qza \
--m-metadata-file subset_GBS/mousemodelspaper_metadata_GBSsubset_noNAN.txt \
--p-state-column tp_days \
--p-individual-id-column mouse_origid \
--p-n-estimators 50 \
--output-dir subset_GBS/feature_volatility

qiime tools export \
--input-path subset_GBS/Output/mousemodelsfinal_GBStp_BC_FirstDistances.qza \
--output-path subset_GBS/exported/mousemodelsfinal_GBStp_BC_FirstDistances

qiime tools export \
--input-path subset_GBS/Output/mousemodelsfinal_GBS_pcoa_BCD_biplot.qza \
--output-path subset_GBS/exported/mousemodelsfinal_GBS_pcoa_BCD_biplot.qza

qiime tools export \
--input-path subset_GBS/Output/mousemodelsfinal_GBS__BCDmatrix.qza \
--output-path subset_GBS/exported/mousemodelsfinal_GBS__BCDmatrix.qza


#------------------------------------------------------------------------------------------------------------------------------------------------------------
setwd("/Users/marlydmejia/Library/CloudStorage/OneDrive-BaylorCollegeofMedicine/Desktop\ Documents-\ Patras\ Lab/Proposals/Manuscripts/Mine/2024_Microbiota_on_pathogen_immunity/seqcoast")
%%%%%%%%%%%%%%%%%%%%%%%%%% R studio %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# Install the package if not already installed - for OTU conservation
install.packages("VennDiagram")
install.packages("dplyr")
install.packages("UpSetR")
install.packages("readr")

library(VennDiagram)
library(dplyr)
library(UpSetR)
library(readr)

# Load feature table (Remove "#" from OTU IDs + sample columns, or else comments out header)
feature_table <- read.table("Decontam_Process/decontam_items_final/OTU_table_gg2_decontam_venn.txt", header = TRUE, sep = "\t", check.names = FALSE)

# Load metadata (should include sample names and Line)
metadata <- read.table("metadata_combinedmouse_VSP_venn.txt", header = TRUE, sep = "\t", stringsAsFactors = FALSE)

head(colnames(feature_table))  # should be "#OTU ID", Sample1, Sample2...
# Convert abundance data to binary presence/absence
feature_table_pa <- feature_table
feature_table_pa[,-1] <- ifelse(feature_table_pa[,-1] > 0, 1, 0)

#### CLASSIC VENN ####
# Get sample names by line group
#HVM_inoculum, HVMw11, HVML_inoculum, HVML_w4, Early_HMb, HVM_VSP
line_samples <- metadata %>% filter(Venn %in% c("HVMInoculum", "HVMF0_vag", "HVMF0_fec", "HVMF0_fecM")) %>%
  group_by(Venn) %>% summarize(Samples = list(sample_name))

# Extract sample names for each line
samples_HVMInoculum <- unlist(line_samples$Samples[line_samples$Venn == "HVMInoculum"])
samples_HVMF0_vag <- unlist(line_samples$Samples[line_samples$Venn == "HVMF0_vag"])
samples_HVMF0_fec <- unlist(line_samples$Samples[line_samples$Venn == "HVMF0_fec"])
samples_HVMF0_fecM <- unlist(line_samples$Samples[line_samples$Venn == "HVMF0_fecM"])

# Function to get OTUs present in any sample in the group
get_present_otus <- function(samples, feature_table) {
  present <- feature_table %>%
    select(`OTU ID`, all_of(samples)) %>%
    rowwise() %>%
    filter(sum(c_across(-`OTU ID`)) > 0) %>%
    pull(`OTU ID`)
  return(unique(present))
}

otus_inoc <- get_present_otus(samples_HVMInoculum, feature_table_pa)
otus_vag <- get_present_otus(samples_HVMF0_vag, feature_table_pa)
otus_fec <- get_present_otus(samples_HVMF0_fec, feature_table_pa)
otus_fecM <- get_present_otus(samples_HVMF0_fecM, feature_table_pa)

quartz()
venn.plot <- venn.diagram(
  x= list(Human = otus_inoc, vaginal = otus_vag, fecal_f = otus_fec, fecal_m = otus_fecM),
  filename = NULL,
  fill = c("#86ADA9", "#D1E0BC", "#b9917f", "#CBABAE"),
  alpha = 0.6,
  cex = 1.25,
  cat.cex = 1.5,
  cat.col = c("#364544", "#545a4b", "#583728", "#665657"),
  main = "Shared OTUs by Line"
)
#b97f84 darker rose
grid::grid.draw(venn.plot)




#### PCoA #### 
# Load necessary libraries
setwd("/Users/marlydmejia/Library/CloudStorage/OneDrive-BaylorCollegeofMedicine/Desktop\ Documents-\ Patras\ Lab/Proposals/Manuscripts/Mine/2024_Microbiota_on_pathogen_immunity/seqcoast/exported")
install.packages("vegan")
library(vegan)    # For distance calculation and PERMANOVA
#[vegan 2.6-10)]
library(ggplot2)  # For plotting
library(dplyr)    # For data manipulation
library(plyr)
library(tidyverse)


microbes_data_samples <- read.csv("filtered_relfreq_filtdecontam/PCoA_input_compositions.csv")
# 1. Prepare the data
# Extract microbes columns (e.g., columns prefixed with 'taxa_')
microbes_data <- microbes_data_samples %>%dplyr::select(starts_with("taxa_"))
metadata_orig <- microbes_data_samples$Original  # Replace with your metadata_swabtp column

# 2. Calculate distance matrix (e.g., euclidean, Bray-Curtis)
dist_matrix <- vegdist(microbes_data, method = "bray")

# 3. Perform PCoA
pcoa_result <- cmdscale(dist_matrix, k = 2, eig = TRUE)  # k = 2 for 2D plot
pcoa_points <- as.data.frame(pcoa_result$points)
colnames(pcoa_points) <- c("PC1", "PC2")

# 4. Perform PERMANOVA
permanova_result <- adonis2(dist_matrix ~ metadata_orig, data = microbes_data)

# Extract p-value and R-squared
p_valueRA <- permanova_result$`Pr(>F)`[1]
r_squaredRA <- permanova_result$R2[1]

# 5. Merge PCoA points with metadata_swabtp
pcoa_points$Original <- metadata_orig

metadata_model <- revalue(metadata_orig, c("Early_HMb" = "HMb",
                                                    "HVM_inoculum" = "HVM inoculum",
                                                    "HVML_inoculum" = "HVML inoculum",
                                                    "HVMw11" = "HVM",
                                                    "HVML_w4" = "HVML"))

pcoa_points$Original <- metadata_model
pcoa_points$Original <- factor(pcoa_points$Original, 
                                levels = c("HVM inoculum",
                                           "HVM",
                                           "HVML inoculum",
                                           "HVML",
                                           "HMb"))
# 6. Plot the PCoA
quartz()
pcoa_plot <- ggplot(pcoa_points, aes(x = PC1, y = PC2, fill = Original, color= Original)) +
  geom_point(shape=21, color="black", stroke=0.5, size = 8, alpha = 0.75) +
  guides(fill=guide_legend(nrow=2)) +
  stat_ellipse(type = "t", level = 0.95, linewidth = 0.75, linetype = "solid", alpha = 0.8) +  # Customize ellipses
  theme_minimal() +
  labs(
    title = "PCoA of microbes Profiles",
    x = paste0("PCoA1 (", round(pcoa_result$eig[1] / sum(pcoa_result$eig) * 100, 1), "%)"),
    y = paste0("PCoA2 (", round(pcoa_result$eig[2] / sum(pcoa_result$eig) * 100, 1), "%)")
  ) +
  theme(axis.title = element_text(family="Arial", size=28, color="black"),
        axis.text = element_text(family = "Arial", size = 24, color="black"),
  ) +
  theme(legend.position = "bottom",
        legend.text = element_text(family="Arial", size = 24, color="black"), 
        legend.justification.bottom = "right",
        legend.title.position = "bottom",
        legend.title = element_text(family="Arial", size = 28, color="black")) +
  scale_fill_manual(values = c("HMb" = "#dad498",
                                "HVM inoculum" = "#1f7373",
                                "HVML inoculum" = "#e67151",
                                "HVM" = "#9fc5c5",
                                "HVML" = "#cab0a0")) +
  scale_color_manual(values = c("HMb" = "#6d651d",
                               "HVM inoculum" = "#0e5656",
                               "HVML inoculum" = "#8c2d20",
                               "HVM" = "#263434",
                               "HVML" = "#5c2d20")) +
  annotate(
    "text", x = max(pcoa_points$PC1) * 1.5, y = max(pcoa_points$PC2)*1.95,
    label = paste0("p-value: ", format.pval(p_valueRA), "\nR²: ", round(r_squaredRA, 3)),
    hjust = 1, vjust = 1, size = 7, color = "black"
  )
# Print the plot
print(pcoa_plot)
#b5a831 dark yellow
#5c2d20 dark red/brown

#Comparing distance matrices
bray_qiime2 <- read.table("BCDmatrix_line/distance-matrix.txt", header = TRUE, row.names = 1)
mantel_test <- mantel(dist_matrix, bray_qiime2)
print(mantel_test)

diff_matrix <- as.matrix(dist_matrix) - as.matrix(bray_qiime2)
print(summary(as.vector(diff_matrix)))

#not similar by tests but visually and component values (11-14 and 12-20 where left is qiime % and right is vegdist)... used this version since it directly outputs to plot




microbesgen_data_samples <- read.csv("filtered_relfreq_filtdecontam/PCoA_input_compositions_generations.csv")
microbesgen_data <- microbesgen_data_samples %>%dplyr::select(starts_with("taxa_"))
metadata_linegen <- microbesgen_data_samples$Line_F  # Replace with your metadata_swabtpcolumn
dist_matrix <- vegdist(microbesgen_data, method = "bray")

pcoa_result <- cmdscale(dist_matrix, k = 2, eig = TRUE)  # k = 2 for 2D plot
pcoa_points <- as.data.frame(pcoa_result$points)
colnames(pcoa_points) <- c("PC1", "PC2")
permanova_result <- adonis2(dist_matrix ~ metadata_linegen, data = microbesgen_data)

p_valueRA <- permanova_result$`Pr(>F)`[1]
r_squaredRA <- permanova_result$R2[1]

pcoa_points$Line_F <- metadata_linegen
metadata_model <- revalue(metadata_linegen, c("HVM_F1" = "HVM F1",
                                               "HVM_F0" = "HVM F0",
                                               "HVML_F1" = "HVML F1",
                                               "HVML_F0" = "HVML F0"))

pcoa_points$Line_F <- metadata_model
pcoa_points$Line_F <- factor(pcoa_points$Line_F, 
                               levels = c("HVM F0",
                                          "HVM F1",
                                          "HVML F0",
                                          "HVML F1"))
# 6. Plot the PCoA
quartz()
pcoa_plot <- ggplot(pcoa_points, aes(x = PC1, y = PC2, fill = Line_F, color= Line_F)) +
  geom_point(shape=21, color="black", stroke=0.5, size = 8, alpha = 0.75) +
  guides(fill=guide_legend(nrow=2)) +
  stat_ellipse(type = "t", level = 0.95, linewidth = 0.75, linetype = "solid", alpha = 0.8) +  # Customize ellipses
  theme_minimal() +
  labs(
    title = "PCoA of microbesgen Profiles",
    x = paste0("PCoA1 (", round(pcoa_result$eig[1] / sum(pcoa_result$eig) * 100, 1), "%)"),
    y = paste0("PCoA2 (", round(pcoa_result$eig[2] / sum(pcoa_result$eig) * 100, 1), "%)")
  ) +
  theme(axis.title = element_text(family="Arial", size=28, color="black"),
        axis.text = element_text(family = "Arial", size = 24, color="black"),
  ) +
  theme(legend.position = "bottom",
        legend.text = element_text(family="Arial", size = 24, color="black"), 
        legend.justification.bottom = "right",
        legend.title.position = "bottom",
        legend.title = element_text(family="Arial", size = 28, color="black")) +
  scale_fill_manual(values = c("HMb F12-15" = "#dad498",
                               "HMb F19-21" = "#f8f6ea",
                               "HVM F0" = "#1f7373",
                               "HVML F0" = "#e67151",
                               "HVM F1" = "#9fc5c5",
                               "HVML F1" = "#cab0a0")) +
  scale_color_manual(values = c("HMb F12-15" = "#6d651d",
                                "HMb F19-21" = "#c9ca1d",
                                "HVM F0" = "#0e5656",
                                "HVML F0" = "#8c2d20",
                                "HVM F1 " = "#263434",
                                "HVML F1" = "#5c2d20")) +
  annotate(
    "text", x = max(pcoa_points$PC1) * 1.25, y = max(pcoa_points$PC2)*2,
    label = paste0("p-value: ", format.pval(p_valueRA), "\nR²: ", round(r_squaredRA, 3)),
    hjust = 1, vjust = 1, size = 7, color = "black"
  )
print(pcoa_plot)


#BCM 
microbesgen_data_samples <- read.csv("filtered_relfreq_filtdecontam/PCoA_input_compositions_generations_HMbONLY.csv")
microbesgen_data <- microbesgen_data_samples %>%dplyr::select(starts_with("taxa_"))
metadata_linegenHMb <- microbesgen_data_samples$Line_F  # Replace with your metadata_swabtpcolumn
dist_matrix <- vegdist(microbesgen_data, method = "bray")

pcoa_result <- cmdscale(dist_matrix, k = 2, eig = TRUE)  # k = 2 for 2D plot
pcoa_pointsHMb <- as.data.frame(pcoa_result$points)
colnames(pcoa_pointsHMb) <- c("PC1", "PC2")
permanova_result <- adonis2(dist_matrix ~ metadata_linegenHMb, data = microbesgen_data)

p_valueRA <- permanova_result$`Pr(>F)`[1]
r_squaredRA <- permanova_result$R2[1]

pcoa_pointsHMb$Line_F <- metadata_linegenHMb
metadata_model <- revalue(metadata_linegenHMb, c("HMb_Fa" = "HMb F12-15",
                                              "HMb_Fx" = "HMb F19-21"))

pcoa_pointsHMb$Line_F <- metadata_model
pcoa_pointsHMb$Line_F <- factor(pcoa_pointsHMb$Line_F, 
                             levels = c("HMb F12-15",
                                        "HMb F19-21"))
# 6. Plot the PCoA
quartz()
pcoa_plot <- ggplot(pcoa_pointsHMb, aes(x = PC1, y = PC2, fill = Line_F, color= Line_F)) +
  geom_point(shape=21, color="black", stroke=0.5, size = 8, alpha = 0.75) +
  guides(fill=guide_legend(nrow=1)) +
  stat_ellipse(type = "t", level = 0.95, linewidth = 0.75, linetype = "solid", alpha = 0.8) +  # Customize ellipses
  theme_minimal() +
  labs(
    title = "PCoA of microbesgen Profiles",
    x = paste0("PCoA1 (", round(pcoa_result$eig[1] / sum(pcoa_result$eig) * 100, 1), "%)"),
    y = paste0("PCoA2 (", round(pcoa_result$eig[2] / sum(pcoa_result$eig) * 100, 1), "%)")
  ) +
  theme(axis.title = element_text(family="Arial", size=28, color="black"),
        axis.text = element_text(family = "Arial", size = 24, color="black"),
  ) +
  theme(legend.position = "bottom",
        legend.text = element_text(family="Arial", size = 24, color="black"), 
        legend.justification.bottom = "center",
        legend.title.position = "bottom",
        legend.title = element_text(family="Arial", size = 28, color="black")) +
  scale_fill_manual(values = c("HMb F12-15" = "#dad498",
                               "HMb F19-21" = "#f8f6ea",
                               "HVM F0" = "#1f7373",
                               "HVML F0" = "#e67151",
                               "HVM F1" = "#9fc5c5",
                               "HVML F1" = "#cab0a0")) +
  scale_color_manual(values = c("HMb F12-15" = "#6d651d",
                                "HMb F19-21" = "#c9ca1d",
                                "HVM F0" = "#0e5656",
                                "HVML F0" = "#8c2d20",
                                "HVM F1 " = "#263434",
                                "HVML F1" = "#5c2d20")) +
  annotate(
    "text", x = max(pcoa_pointsHMb$PC1) * 2.5, y = max(pcoa_pointsHMb$PC2)*2,
    label = paste0("p-value: ", format.pval(p_valueRA), "\nR²: ", round(r_squaredRA, 3)),
    hjust = 1, vjust = 1, size = 7, color = "black"
  )
# Print the plot
print(pcoa_plot)





#AIGH community comparison at baseline and after 2 weeks adjustment
#Switch between d01 and A01 in csv title, all else stays the same for each figure
microbes_data_samples <- read.csv("filtered_relfreq_filtdecontam/PCoA_AIGH_d01.csv")
# 1. Prepare the data
# Extract microbes columns (e.g., columns prefixed with 'taxa_')
microbes_data <- microbes_data_samples %>%dplyr::select(starts_with("taxa_"))
metadata_swabtp<- microbes_data_samples$Treatment  # Replace with your metadata_swabtp column

# 2. Calculate distance matrix (e.g., euclidean, Bray-Curtis)
dist_matrix <- vegdist(microbes_data, method = "bray")

# 3. Perform PCoA
pcoa_result <- cmdscale(dist_matrix, k = 2, eig = TRUE)  # k = 2 for 2D plot
pcoa_points <- as.data.frame(pcoa_result$points)
colnames(pcoa_points) <- c("PC1", "PC2")

# 4. Perform PERMANOVA
permanova_result <- adonis2(dist_matrix ~ metadata_swabtp, data = microbes_data)

# Extract p-value and R-squared
p_valueRA <- permanova_result$`Pr(>F)`[1]
r_squaredRA <- permanova_result$R2[1]

# 5. Merge PCoA points with metadata_swabtp
pcoa_points$Treatment <- metadata_swabtp

metadata_model <- revalue(metadata_swabtp, c("Mock 0.5% glycerol in PBS" = "Mock",
                                             "L. crispatus (VSP002.1 StrepR)" = "L. crispatus",
                                             "GBS A909" = "GBS",
                                             "P. bivia StrepR" = "P. bivia"))

pcoa_points$Treatment <- metadata_model
pcoa_points$Treatment <- factor(pcoa_points$Treatment, 
                                levels = c("Mock",
                                           "L. crispatus",
                                           "GBS",
                                           "P. bivia"))

# 6. Plot the PCoA
quartz()
pcoa_plot <- ggplot(pcoa_points, aes(x = PC1, y = PC2, fill = Treatment, color= Treatment)) +
  geom_point(shape=21, color="black", stroke=0.5, size = 8, alpha = 0.75) +
  stat_ellipse(type = "t", level = 0.95, linewidth = 0.75, linetype = "solid", alpha = 0.8) +  # Customize ellipses
  theme_minimal() +
  labs(
    title = "PCoA of microbes Profiles",
    x = paste0("PCoA1 (", round(pcoa_result$eig[1] / sum(pcoa_result$eig) * 100, 1), "%)"),
    y = paste0("PCoA2 (", round(pcoa_result$eig[2] / sum(pcoa_result$eig) * 100, 1), "%)")
  ) +
  theme(axis.title = element_text(family="Arial", size=20, color="black"),
        axis.text = element_text(family = "Arial", size = 16, color="black"),
  ) +
  theme(legend.position = "bottom",
        legend.text = element_text(family="Arial", size = 16, color="black"), 
        legend.justification.bottom = "center",
        legend.title.position = "bottom",
        legend.title = element_text(family="Arial", size = 20, color="black")) +
  scale_fill_manual(values = c("Mock" = "#fffaf4",
                               "L. crispatus" = "#9fc5c5",
                               "GBS" = "#5f7373",
                               "P. bivia" = "#c67151"))  +
  scale_color_manual(values = c("Mock" = "#100a00",
                                "L. crispatus" = "#9fb5c5",
                                "GBS" = "#5f7c73",
                                "P. bivia" = "#c69151")) +
  annotate(
    "text", x = max(pcoa_points$PC1) * 2, y = max(pcoa_points$PC2)*1.95,
    label = paste0("p-value: ", format.pval(p_valueRA), "\nR²: ", round(r_squaredRA, 3)),
    hjust = 1, vjust = 1, size = 4, color = "black"
  )
# Print the plot
print(pcoa_plot)
