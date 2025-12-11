.libPaths( c( .libPaths(), "/usr/local/lib/R/site-library") )

library(dplyr)
library(optparse)
library(ArchR)
library(Cairo)
library(BSgenome.Mmusculus.UCSC.mm10)

set.seed(666)

option_list = list(
	make_option(c("-a", "--arrow_folder"),default=NULL, 
				help="arrow file root", metavar="character"), 
	make_option(c("-s", "--samples"),default=NULL, 
				help="samplesheet", metavar="character"),
	make_option(c("-t", "--threads"),default=8, 
				help="threads", type="integer"),
	make_option(c("-g", "--genome"),default='hg19', 
				help="genome build", metavar="character"),
	make_option(c("-o", "--project_path"),default='.', 
				help="project output path", metavar="character")
)

opt_parser = OptionParser(option_list=option_list)
opt = parse_args(opt_parser)

addArchRThreads(opt$threads)
addArchRGenome(opt$genome)

if(is.null(opt$samples)){
	opt$samples <- list.files(opt$arrow_folder, pattern = '*.arrow$') %>% gsub('.arrow$','',.)
}


createProj <- function(arrowFileRoot, sampleNames, projPath){
	pathToMacs2 <- findMacs2() 
	arrowFiles <- paste0(arrowFileRoot,'/', sampleNames, ".arrow")
	print(arrowFiles)
	doubScores <- addDoubletScores(
		input = arrowFiles,
		k = 10,
		knnMethod = 'UMAP',
		LSIMethod = 1
	)
	proj <- ArchRProject(ArrowFiles = arrowFiles, 
						 outputDirectory = projPath,
						 copyArrows = T)
	
	#filter doublet
	proj <- filterDoublets(proj)
	
	#filter TSS
	idxPass <- which(proj$TSSEnrichment >= 10)
	cellsSample <- proj$cellNames[idxPass]
	proj <- proj[cellsSample, ]
	
	saveArchRProject(ArchRProj = proj, dropCells = T, load=T)
}

#createProj(opt$arrow_folder, opt$samples, opt$project_path)

#reload project 
print(opt$project_path)
proj <- loadArchRProject(opt$project_path)
pathToMacs2 <- findMacs2() 

#proj <- addIterativeLSI(
#  ArchRProj = proj,
#  useMatrix = "TileMatrix",
#  name = "IterativeLSI",
#  iterations = 2,
#  clusterParams = list( #See Seurat::FindClusters
#    resolution = c(0.2),
#    sampleCells = 10000,
#    n.start = 10
#  ),
#  varFeatures = 25000,
#  dimsToUse = 1:50
#)


#proj <- addClusters(
#  input = proj,
#  reducedDims = "IterativeLSI",
#  method = "Seurat",
#  name = "Clusters",
#  resolution = 1
#)
#saveArchRProject(ArchRProj = proj)

proj <- addGroupCoverages(ArchRProj = proj, groupBy = "Clusters")


proj <- addReproduciblePeakSet(
  ArchRProj = proj, 
  groupBy = "Clusters", 
  pathToMacs2 = pathToMacs2
)
proj <- addPeakMatrix(proj)

saveArchRProject(ArchRProj = proj)

