library(dplyr)
library(optparse)
library(ArchR)
library(Cairo)

set.seed(666)
option_list = list(
  make_option(c("-s", "--sample_csv"),default=NULL, 
              help="sample sheet",metavar="character"), 
  make_option(c("-t", "--threads"),default=8, 
              help="threads", type="integer"),
  make_option(c("-g", "--genome"),default='hg19', 
              help="genome build", metavar="character")
)

opt_parser = OptionParser(option_list=option_list)
opt = parse_args(opt_parser)

addArchRThreads(opt$threads)
addArchRGenome(opt$genome)

df <- read.csv(opt$sample_csv)
paths <- df$cr_folder
inputFiles <- paste0(paths, "/atac_fragments.tsv.gz")


print(inputFiles)

ArrowFiles <- createArrowFiles(
  inputFiles = inputFiles,
  sampleNames = df$name,
  filterTSS = 4, #Dont set this too high because you can always increase later
  filterFrags = 1000,
  addTileMat = TRUE,
  addGeneScoreMat = TRUE
)

