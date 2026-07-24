suppressPackageStartupMessages(library(plyr))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(Rcpp))
suppressPackageStartupMessages(library(RcppParallel))
suppressPackageStartupMessages(library(RcppArmadillo))
suppressPackageStartupMessages(library(edgeR))
suppressPackageStartupMessages(library(DESeq2))
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(reshape2))
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(igraph))
suppressPackageStartupMessages(library(cowplot))




#preprocessing network functions
FindGenesForNetwork <- function(obj,fraction){
  #downsample obj to overcome different cluster sizes
  objDown <- subset(obj, downsample = 200)

  #genes which are in %(fraction) of samples in one cell type in downsampled seurat_obj
  CellTypesDown <- SplitObject(obj = objDown, split.by = "type")
  MoreGenesDown <- NULL
  for (i in 1: length(CellTypesDown)){
    MoreGenesDown[[i]] <- SelectGenes(CellTypesDown[[i]], fraction)
  }
  MoreGenesDown <- MoreGenesDown %>% unlist() %>% unique()

  #genes which are in %(fraction) of samples in one cell type in original seurat_obj
  CellTypes <- SplitObject(obj = obj, split.by = "type")
  MoreGenes <- NULL
  for (i in 1: length(CellTypes)){
    MoreGenes[[i]] <- SelectGenes(CellTypes[[i]], fraction)
  }
  MoreGenes <- MoreGenes %>% unlist() %>% unique()

  #genes which are highly expressed in one cell type
  TopExpressed <- TopExpressedGenes(obj, 200)
  #GenesFinal <- c(GeneList, MoreGenes, TopExpressed) %>% unique()
  GenesFinal <- c(MoreGenesDown, MoreGenes, TopExpressed) %>% unique()
  #GenesFinal <- c(MoreGenesDown, MoreGenes) %>% unique()

  return(GenesFinal)

} #convenience function

SelectGenes <- function(obj,fraction=0.05, group.by=NULL, gene_list=NULL, assay = NULL){

  # get the expression matrix
  expr_mat <- GetCounts(obj)

  # binarize counts matrix in chunks to save memory
  n_chunks <- ceiling(ncol(expr_mat) / 10000)

  if(n_chunks == 1){
    chunks <- factor(rep(1), levels=1)
  } else{
    chunks <- cut(1:nrow(expr_mat), n_chunks)
  }
  expr_mat <- do.call(rbind, lapply(levels(chunks), function(x){
    cur <- expr_mat[chunks == x,]
    cur[cur > 0] <- 1
    cur
  }))

  group_gene_list <- list()
  if(!is.null(group.by)){
    # identify genes that are expressed
    groups <- unique(obj@meta.data[[group.by]])
    for(cur_group in groups){

      # subset expression matrix by this group
      cur_expr <- expr_mat[,obj@meta.data[[group.by]] == cur_group]

      gene_filter <- Matrix::rowSums(cur_expr) >= round(fraction*ncol(cur_expr));
      group_gene_list[[cur_group]] <- rownames(obj)[gene_filter]
    }
    gene_list <- unique(unlist(group_gene_list))

  } else{
    # identify genes that are expressed in at least some fraction of cells
    gene_filter <- Matrix::rowSums(expr_mat) >= round(fraction*ncol(obj));
    gene_list <- rownames(obj)[gene_filter]
  }

  # make sure that there aren't duplicates
  gene_list <- unique(gene_list)



  # make sure there's more than 0 genes:
  if(length(gene_list) == 0){
    stop("No genes found")
  }


  # add genes to gene list
  #seurat_obj <- SetWGCNAGenes(seurat_obj, gene_list, wgcna_name)

  # return updated seurat obj
  #seurat_obj
  gene_list
} #helper function #extract data
TopExpressedGenes <- function(obj, n ) {
  DataExp <- AggregateExpression(obj) %>% as.data.frame() # maybe average is here better

  result <- lapply(DataExp, function(col) {
    ord <- order(col, decreasing = TRUE, na.last = NA)
    head(rownames(DataExp)[ord], n)
  })
  result <- result %>% unlist() %>% unique()
  return(result)
} #helper function #extract data

FilterObjForNetwork <- function(OBJ, Genes){
  objCounts <- GetCounts(OBJ)
  #objExpr <- rowSums(objCounts) %>% as.data.frame()
  #WithExpression <- objExpr %>% filter(.>0) %>% rownames()
  #WithOutExpression <- objExpr %>% filter(.==0) %>% rownames()
  #write.table(WithOutExpression,paste0("4A_New/", NAME ,"_WithoutExpression.txt"), row.names = F, col.names = F, quote = F)
  objCounts_new <- objCounts[Genes,]
  objCounts_new_sparse <- as(as.matrix(objCounts_new), "dgCMatrix")
  obj_New <- CreateSeuratObject(counts=objCounts_new_sparse)
  obj_New$time <- OBJ$time
  obj_New$type <- OBJ$type
  Idents(obj_New) <- Idents(OBJ)
  obj_New@reductions <- OBJ@reductions
  #saveRDS(obj_New, paste0("4A_New/", NAME, "_WithoutZeroExpression.rds"))
  return(obj_New)
} #helper function #data transformation step




#wTO calculations core functions
WtoScore <- function(Data, overlap, method){
  CorrOver <- CorrelationOverlap(Data = Data, Overlap = overlap, method = method) %>%
    CalcWto(., sign="sign") %>%
    InColumn()
  return(CorrOver)
} #convenience function

CorrelationOverlap <- function (Data, Overlap, method){
  if (method == "p"){
    COR <- cp_cor(t(Data))
  }else if (method == "s"){
    COR <- spearman_cor(t(Data))
  }
  rownames(COR) <- rownames(Data)
  colnames(COR) <- rownames(Data)
  COR[!is.finite(COR)] = 0
  COR[is.na(COR)] = 0
  A = subset(COR, rownames(COR) %in% Overlap)
  return(A)
} #helper function #calculation step
CalcWto <- function (A, sign = c("abs", "sign")){
  if (sign %in% c("abs", "absolute")) {
    A = abs(A)
  }
  A_TF = as.data.frame(subset(A, select = row.names(A)))
  C = as.matrix(A) %*% t(A)
  W = C + A_TF
  KI = rowSums(abs(A), na.rm = T)
  KII <- KI
  K <- sapply(KII,pmin,y=KI)
  WTO = round(W/(K + 1 - abs(A_TF) ), 3)
  return(WTO)
} #helper function #calculation step
InColumn <- function (d){
  upperTriangle <- upper.tri(d, diag = F)
  d.upperTriangle <- d
  d.upperTriangle[!upperTriangle] <- NA
  d_melted <- data.table::as.data.table(stats::na.omit(reshape2::melt(as.matrix(d.upperTriangle),
                                                                      value.name = "correlationCoef")))
  names(d_melted) <- c("Node.1", "Node.2", "wTO")
  return(d_melted)
} #helper function #data transformation step



#calculate consensus networks
CalcConsNet <- function(seurat_obj, celltype, n, metas, size, overlap, methodMeta, methodWTO, methodCons = "median", methodNorm = "log1p", base_seed = 100){
  ClusterType <- subset(seurat_obj, subset = type == celltype)
  indices <- seq_len(n)
  WTOs <- plyr::llply(indices, function(i) {
    current_seed <- base_seed + i
    CalcNet(ClusterType, metas = metas, size = size, overlap = overlap, methodMeta = methodMeta, methodWTO = methodWTO, methodNorm = methodNorm, seed = current_seed)
  }, .progress = "text")
  WTOs <- TransformWeights(WTOs)

  if (methodCons == "median"){
    Calcs <- apply(WTOs[, -c(1:2)], 1, median)
  }else if (methodCons == "mean"){
    Calcs <-apply(WTOs[, -c(1:2)], 1, mean)
  }
  WTOsFinal <- WTOs[,c(1:2)]
  WTOsFinal$WTO <- round(Calcs,3)
  return(WTOsFinal)
} #convenience function

MakeMetaCells <- function(obj, metas = 25, size = 25, assay = "RNA", layer = "counts", name = "Meta", method = "avg",seed =NULL){
  if(!is.null(seed)) set.seed(seed) # Set it locally
  RS_map <- lapply(seq_len(metas), function(x) sample(seq_len(ncol(obj)), size = size, replace = T))
  RS_map <- do.call(rbind, RS_map)
  exprs_old <- SeuratObject::LayerData(obj, assay = assay, layer = layer)
  n_cells   <- ncol(exprs_old)
  mask <- matrix(0, nrow = n_cells, ncol = metas, dimnames = list(colnames(exprs_old), paste0(name, "_", seq_len(metas))))
  for(i in seq_len(metas)){
    idx  <- RS_map[i, ]
    freq <- table(idx)                       # integer frequencies
    mask[as.integer(names(freq)), i] <- as.numeric(freq)
  }
  mask <- Matrix::Matrix(mask, sparse = TRUE)
  new_exprs <- (exprs_old %*% mask)
  if (method == "avg"){
    new_exprs <- new_exprs/size
  }
  new_exprs <- new_exprs
  colnames(new_exprs) <- paste0(name, "_", 1:ncol(new_exprs))
  rownames(RS_map) <- paste0(name, "_", 1:ncol(new_exprs))
  colnames(RS_map) <- paste0("RP_", 1:ncol(RS_map))
  metacell_obj <- Seurat::CreateSeuratObject(counts = new_exprs, assay = assay)
  metacell_obj
  return(metacell_obj)
} #helper function #data transformation step
CalcNet <- function(data, metas, size, overlap, methodMeta, methodWTO, methodNorm, seed = NULL){
  Meta <- MakeMetaCells(data, metas = metas, size = size, method = methodMeta, seed = seed)
  MetaCounts <- GetCounts(Meta)
  #include normalization methods
  if (methodNorm == "DESeq"){
    MetaCounts <- Norm_DESeq(MetaCounts)
  } else if (methodNorm == "EdgeR"){
    MetaCounts <- Norm_EdgeR(MetaCounts)
  } else {
    MetaCounts <- log1p(MetaCounts)
  }

  WTO <- WtoScore(MetaCounts, overlap = overlap, method = methodWTO)
  return(WTO)
} #helper function #calculation step
GetCounts <- function(obj){
  RawCounts <- as.matrix(obj@assays$RNA$counts) %>% as.data.frame()
  return(RawCounts)
} #helper function #extract data
Norm_DESeq <- function(Counts){
  Network <- colnames(Counts)
  colData <- data.frame(Net = as.factor(rep(c("ConA", "ConB"), each=length(Network)/2)))
  dds <- DESeqDataSetFromMatrix(countData = Counts, colData = colData, design = ~ Net)
  dds <- DESeq(dds, quiet = T)
  Counts_Norm <- counts(dds, normalized = TRUE)
  return(Counts_Norm)
} #helper function #normalization step
Norm_EdgeR <- function(Counts){
  y <- DGEList(counts=Counts)
  y <- calcNormFactors(y,method = "TMM")
  cpmTMM <- cpm(y, log=F) %>% as.data.frame()
  rownames(cpmTMM) <- rownames(Counts)
  return(cpmTMM)
} #helper function #normalization step
TransformWeights <- function(data) {
  if (!is.list(data) || !all(sapply(data, is.data.frame))) { # Ensure input is a list of data frames
    stop("data must be a list of data.frames.")
  }
  weight_list <- lapply(seq_along(data), function(i) {  # Extract and rename weights
    dt <- data.table::as.data.table(data[[i]][, 1:3])
    data.table::setnames(dt, 3, paste0(names(dt)[3], i))
    return(dt)
  })
  # Merge weights using pairwise full joins
  weight = Reduce(function(x, y) merge(x, y, by = c("Node.1", "Node.2"), all = TRUE), weight_list)
  return(weight)
} #helper function #data transformation step


#plotting and summarizing wTO network functions
AnalyzeWtoNetwork <- function(WTO, name, TF, SymbolsAllGenes){
  XNet = graph_from_data_frame(WTO, directed = FALSE)
  modules <- cluster_louvain(XNet, weights = abs(E(XNet)$norm))
  XNet <- set_vertex_attr(XNet,"Modules", value = membership(modules))
  V(XNet)$color <- membership(modules)
  XNet <- set_vertex_attr(XNet,"ModNames", value = paste0("M", V(XNet)$color,"_", V(XNet)$name))
  XNet <- set_vertex_attr(XNet,"membership", value = membership(modules))
  Hubs <- names(degree(XNet))[degree(XNet) >= quantile(degree(XNet), prob=0.9)]
  TFs <- V(XNet)$name[V(XNet)$name %in% TF]
  CentralityScore <- degree(XNet)/(length(V(XNet)$name)-1)
  numberOfModules <- modules %>% length()
  numberOfNodes <- V(XNet) %>% length()
  numberOfLinks <- E(XNet) %>% length()
  Modularity <- modularity(modules)
  NetRes <- cbind(Net=name, Nodes=numberOfNodes, Links=numberOfLinks, Modules=numberOfModules,
                  Hubs=length(Hubs), TFs=length(TFs), Modularity=round(Modularity,2))
  NetRes <- data.frame(NetRes, stringsAsFactors=F)
  write.csv(NetRes, paste0("NetRes_",as.character(name),".csv"), row.names=F)
  membershipVec <- membership(modules)
  degreeVec     <- degree(XNet)
  Nodes <- data.frame(Node =names(membershipVec), stringsAsFactors = FALSE)
  Nodes$ID <- SymbolsAllGenes$Gene_stable_ID[match(Nodes$Node, SymbolsAllGenes$Gene_name)]
  Nodes$TF <- Nodes$Node %in% TF
  Nodes$Module <- paste0("M", membershipVec[Nodes$Node])
  Nodes$Degree <- degreeVec[Nodes$Node]
  Nodes$Hubs <- Nodes$Node %in% Hubs
  Nodes <- Nodes[match(V(XNet)$name, Nodes$Node), ]
  Nodes <- data.frame(Nodes, stringsAsFactors=F)
  write.csv(Nodes, paste0("Nodes_",as.character(name),".csv"), row.names=F)
  Result <- list(net = XNet, hubs= Hubs,modules = Mod, TFs = TFs, CentralityScoreNorm = CentralityScore,
                 summary = NetRes, Nodes = Nodes)
  return(Result)
} #output table

ColorModules <- function(Net){

  OceanSunset= c("#ffadad","#9bf6ff","#ffd6a5","#a0c4ff","#caffbf","#fdffb6","#bdb2ff","#ffc6ff")
  #OceanSunset <- c("#003A52","#0A9396","#E9D8A6","#9B2226","#BB3E03","#94D2BD","#CA6702","#AE2012","#005F73")
  n <- V(Net)$color %>% unique() %>% length()
  for (i in 1:n){
    V(Net)$color[which(V(Net)$color == i)] <- OceanSunset[i]}
  return(V(Net)$color)
} #helper function
PlotNetworkModules <- function(XNet, name ){#, Color = "grey"){
  #OceanSunset <- c("#001219","#0A9396","#E9D8A6","#9B2226","#94D2BD","#CA6702","#BB3E03","#AE2012","#005F73")
  Hubs <- names(degree(XNet))[degree(XNet) >= quantile(degree(XNet),prob=0.9) ]

  V(XNet)$shape = 'circle'
  V(XNet)$color <- ColorModules(XNet)
  edge.start <- ends(XNet, es=E(XNet), names=F)[,1]
  edge.col <- V(XNet)$color[edge.start]
  labelsVertex <- ifelse( V(XNet)$name %in% Hubs, V(XNet)$name, NA )
  V(XNet)$name <- V(XNet)$ModNames
  #circle_layout <- layout_in_circle(XNet, order = sorted_vertex_ids)
  circle_layout <-layout_in_circle(XNet, order=order(V(XNet)$ModNames))
  #l <- layout_with_fr(net.bg)
  #l <- norm_coords(l, ymin=-1, ymax=1, xmin=-1, xmax=1)
  #png(paste0("Net_",name,"_modules.png"))
  .doPlot <- function() {
    plot(XNet, vertex.size =ifelse(degree(XNet) >= quantile(degree(XNet),prob=0.9) , 7, 3 ),
       vertex.label = labelsVertex, vertex.label.cex = 1.5,
       vertex.label.dist=1.2,
       edge.width = E(XNet)$weight,  edge.color=edge.col,
       layout=circle_layout, vertex.label.color = "black", main = name)
    legend("topright", c(paste0("Nodes: ",length(V(XNet)$name)),
                       paste0("Links: ", length(E(XNet)$WTO)),
                       paste0("Hubs: ", length(Hubs)),
                       paste0("Modules: ", length(unique(V(XNet)$color))) ) , pch=21,
         col="black", pt.bg="black", pt.cex=1.5, cex=1.5, bty="n", ncol=1)
  }
  .doPlot()
    #legend("topleft", "B",bty = "n",text.font = 10)
} #plot
PlotNetwork <- function(XNet, name, TFs ){
  values=c(Dm11="#ffbe0b", Dm8="#44b9d4",DmDRA1="#fd72b3", DmDRA2="#7f32ec" )
  Hubs <- names(degree(XNet))[degree(XNet) >= quantile(degree(XNet),prob=0.9) ]
  V(XNet)$shape = 'circle'
  V(XNet)$color <- "black"
  labelsVertex <- ifelse( V(XNet)$name %in% Hubs, V(XNet)$name, NA )
  TFs <- V(XNet)$name[V(XNet)$name %in% TFs]
  V(XNet)$color[which(V(XNet)$name  %in% Hubs)] <- values[name]
  V(XNet)$color[which(V(XNet)$name %in% TFs)] <- "#F27A02"
  E(XNet)$color <- "grey"
  #E(XNet)$color[E(XNet)$norm > 0.8] <- "grey40"
  E(XNet)$color[E(XNet)$norm > 0.9] <- values[name]
  E(XNet)$color[E(XNet)$norm < 0] <- "darkred"
  #E(XNet)$color[E(XNet)$edge_betweeness == max(E(XNet)$edge_betweeness) ] <- "#00f5d4"
  V(XNet)$name <- V(XNet)$ModNames
  circle_layout <-layout_in_circle(XNet, order=order(V(XNet)$ModNames))
  #par(mfrow = c(1,2))
  .doPlot <- function() {
    plot(XNet, vertex.size =ifelse(degree(XNet) >= quantile(degree(XNet),prob=0.9) , 7, 3 ),
       vertex.label = labelsVertex, vertex.label.cex = 1.5,
       vertex.label.dist=1.2,
       edge.width = E(XNet)$weight, #edge.color=edge.col,
       layout=circle_layout, vertex.label.color = "black", main = name)
    legend("topright", c(paste0("Nodes: ",length(V(XNet)$name)),
                       paste0("Links: ", length(E(XNet)$WTO)),
                       paste0("neg Links: ", count(E(XNet)$norm < 0)) ,
                       paste0("wTO > 0.9: ", count(E(XNet)$norm > 0.9)),
                       paste0("Hubs: ", length(Hubs)) ,
                       paste0("TFs: ", length(TFs) ) ),
         pch=21, col="black", pt.bg=c("black","black","darkred", values[name], "black","#F27A02" ), pt.cex=1.5, cex=1.5, bty="n", ncol=1)
  }
  .doPlot()
  #legend("topleft", "A",bty = "n",text.font = 10)
} #plot
PlotSideBySide <- function(XNet, name, TFs){
  svg(paste0("Nets_",name,".svg"), width = 12, height = 8)
  par(mfrow = c(1,2))
  PlotNetwork(XNet, name, TFs)
  PlotNetworkModules(XNet, name)
  dev.off()
  #par(mfrow=c(1,1))
} #plot
PlotWTODistribution <- function(WTO){
  dfm <- melt(WTO, id=c("Node.1", "Node.2"))
  colnames(dfm) <- c("Node.1", "Node.2", "type", "WTO score")
  ggplot(dfm, aes(x=type, y=`WTO score`, fill = type))+
    geom_violin(draw_quantiles = 0.9 )+
    scale_fill_manual(values=c("#ffbe0b", "#44b9d4","#fd72b3", "#7f32ec" ))+
    ggtitle("WTO score distribution per cell type")

} #helper function


#network comparison core function
TauSpecificity <- function(Data, network_names = NULL, tau_threshold = 0.8, cutoff = 0.33) {
  Data1 <- lapply(Data, normScore)
  Data2 <- lapply(Data1, filterData, cutoff)
  graphs <- lapply(Data2, graph_from_data_frame, directed = F)

  if (length(graphs) < 2) {
    stop("Provide at least two networks.")
  }

  if (is.null(network_names)) {
    network_names <- paste0("network_", seq_along(graphs))
  }

  if (length(network_names) != length(graphs)) {
    stop("network_names must match number of graphs.")
  }

  # Union of all nodes
  all_nodes <- unique(unlist(lapply(graphs, function(g) V(g)$name)))

  # Initialize matrix
  values <- matrix(
    0,
    nrow = length(all_nodes),
    ncol = length(graphs),
    dimnames = list(all_nodes, network_names)
  )

  # Fill matrix with normalized degrees
  for (i in seq_along(graphs)) {
    g <- graphs[[i]]
    deg <- degree(g)
    n <- vcount(g)

    deg_norm <- if (n > 1) deg / (n - 1) else rep(0, length(deg))
    names(deg_norm) <- names(deg)

    values[names(deg_norm), i] <- deg_norm
  }

  # Presence count
  presence_count <- rowSums(values > 0)

  # Tau calculation
  tau <- apply(values, 1, function(x) {
    if (max(x) == 0) {
      NA_real_
    } else {
      sum(1 - (x / max(x))) / (length(x) - 1)
    }
  })

  # Specific network assignment (FIXED)
  specific_network <- character(length(all_nodes))

  for (i in seq_len(nrow(values))) {
    x <- values[i, ]
    t <- tau[i]
    pc <- presence_count[i]

    if (pc == 0) {
      specific_network[i] <- NA_character_
    } else if (pc == 1 && t > tau_threshold) {
      specific_network[i] <- names(x)[which(x > 0)]
    } else if (pc == 1 && t < tau_threshold) {
      specific_network[i] <- "not_specific"
    } else if (is.na(t) || t < tau_threshold) {
      specific_network[i] <- "not_specific"
    } else {
      max_nets <- names(x)[x == max(x)]
      specific_network[i] <- if (length(max_nets) > 1) "shared" else max_nets
    }
  }

  data.frame(Node = all_nodes, values, Tau = tau, Presence_count = presence_count,
             Specific_network = specific_network, row.names = NULL)
} #helper function #calculation step

normScore <- function(WTO){
  x <- WTO$WTO
  WTO$norm <- normalize(abs(x)) * ifelse(x < 0, -1, 1)
  return(WTO)
} #helper function #data transformation step
filterData <- function(DF, cutoff = 0.33){
  DF <- DF %>% filter(abs(norm) > cutoff)
} #helper function #data transformation step

CompareNetworks <- function (Data, Code, cutoff = 0.33, stretch = F) {
  `:=` <- data.table::`:=`
  BASE = CreateFullBase(x = Data, Code = Code)
  Nodes = BASE[[2]]
  if (length(Nodes$Nodes) < 2) {
    stop("Not enough Nodes. Please use a higher cutoff.")
  }
  BASE = BASE[[1]]
  BASE = subset(BASE, (BASE$Node.1 %in% Nodes$Nodes & BASE$Node.2 %in% Nodes$Nodes))

  if (stretch == TRUE) {
    mini_base = BASE[, 3:ncol(BASE)]
    mini_base = apply(mini_base, 2, function(x) normalize(abs(x)) * ifelse(x < 0, -1, 1))
    BASE = cbind.data.frame(BASE[, 1:2], mini_base)
    rm(mini_base)
  }

  CAT_BASE = Categorize(M = BASE[, 3:ncol(BASE)], cutoff = cutoff)
  Stay = rowSums(abs(CAT_BASE))
  CAT_BASE = subset(CAT_BASE, Stay > 0)
  BASE = subset(BASE, Stay > 0)
  message(paste("Total of edges (inside the cutoff):", nrow(BASE)))
  PhiCalc <- CategorizeLinks(CAT_BASE, BASE)
  PhiCalc$strengthScore = sqrt(apply(BASE[, 3:ncol(BASE)]^2, 1, sum))/sqrt(rowSums(abs(CAT_BASE)))
  PhiCalc$internalScore = sqrt(apply((BASE[, 3:ncol(BASE)] - CAT_BASE)^2, 1, sum))/sqrt(rowSums(abs(CAT_BASE)))
  PhiCalc$internalScore[PhiCalc$internalScore > 1] <- 1
  PhiCalc$strengthScore[rowSums(abs(CAT_BASE)) == 0] <- 0
  PhiCalc$strengthScore[PhiCalc$strengthScore > 1] <- 1
  PhiCalc = data.table::data.table(PhiCalc)
  PhiCalc$scoreRatio = PhiCalc$strengthScore/PhiCalc$internalScore
  PhiCalc = subset(PhiCalc, select = c("Node.1", "Node.2", Code, "phi",
                                       "phi_tilde","neg" ,"strengthScore", #"Score_Phi", "Score_Phi_tilde",
                                       "internalScore", "scoreRatio"))
  return(PhiCalc)
}

CreateFullBase = function(x, Code){
  message('Starting now.')
  FULL_Bases = list()
  NODES_Bases = list()
  for ( i in 1:length(x)){
    # message(i)
    X = x[[i]]
    if(all(X[3]==0)){
      message = paste(Code[i], 'contains only links with weight zero. Consider removing this network.')
      stop(message)
    }
    names(X)[1:2] = c('Node.1', 'Node.2')

    NODES_Bases[[i]] = data.frame(Nodes = unique(c(as.character(X$Node.1),
                                                   as.character(X$Node.2))))
    message(paste(Code[i],'contains', nrow(X), 'edges and', nrow(NODES_Bases[[i]]), 'nodes.'))

    if(nrow(X)>0){
      FULL_Bases[[i]] = OrderNames(X)
      names(FULL_Bases[[i]])[3] = as.character(Code[i])
    }
  }
  Bases = suppressMessages(plyr::join_all(FULL_Bases, type = "full"))
  Bases[is.na(Bases)] <- 0
  Nodes = suppressMessages(plyr::join_all(NODES_Bases, type = "inner"))
  if(any(duplicated(data.frame(Bases$Node.1, Bases$Node.2)))){
    warning('You have duplicated links. Results will be presented, but you should double check your input.')
  }
  message(paste('Total of nodes:', nrow(Nodes)))
  message(paste('Total of edges:', dim(Bases)[1]))
  return(list(Bases, Nodes))
}  #helper function #data transformation step
Categorize = function(M, cutoff = cutoff){
  message('Coding correlations.')
  M[M > cutoff]<- 1
  M[M < -cutoff]<- -1
  M[M >= -cutoff & M <= cutoff]<-0
  return(M)
} #helper function #data transformation step
CategorizeLinks <- function(df, base) {

  link_names <- paste0(colnames(df))

  result <- t(apply(df, 1, function(row) {
    existing_idx <- which(row != 0)
    negative_idx <- which(row == -1)

    existing_links <- if (length(existing_idx) > 0)
      paste(link_names[existing_idx], collapse = ".")
    else NA

    negative_links <- if (length(negative_idx) > 0)
      paste(link_names[negative_idx], collapse = ".")
    else NA

    if (length(existing_idx) == 0) {
      category <- "b"
    } else {
      all_exist <- length(existing_idx) == length(row)
      same_sign <- length(unique(sign(row[existing_idx]))) == 1

      if (all_exist && same_sign) {
        category <- "a"
      } else if (!all_exist && same_sign) {
        category <- "g"
      } else {
        category <- "b"
      }
    }

    c(category, existing_links, negative_links)
  }))

  result <- cbind(base,result)
  result <- as.data.frame(result, stringsAsFactors = FALSE)
  colnames(result) <- c(colnames(base),"phi", "phi_tilde", "neg")
  result$phi_tilde[result$phi == "a"] <- "a"
  result$phi_tilde[result$phi == "g"] <- paste0("g.", result$phi_tilde[result$phi == "g"])
  result$phi_tilde[result$phi == "b"] <- paste0("b.", result$phi_tilde[result$phi == "b"])
  result
} #helper function #data transformation step
OrderNames = function (M) {
  `%<>%` <- magrittr::`%<>%`
  M$Node.1  %<>% as.character()
  M$Node.2  %<>% as.character()
  n1 = apply(M[, 1:2], 1, min)
  n2 = apply(M[, 1:2], 1, max)
  df = data.table::data.table(Node.1 = n1, Node.2 = n2, cor = M[,
                                                                3])
  names(df)[3] = "cor"
  df = subset(df, df$Node.1 != df$Node.2)
  df = subset(df, !is.na(df$Node.1))
  df = subset(df, !is.na(df$Node.2))
  df = subset(df, !is.na(df$cor))
  return(df)
} #helper function #data transformation step
normalize <- function(x) {
  return((x- min(x)) /(max(x)-min(x)))
} #helper function #data transformation step


#plotting and summarizing wTO network functions

PlotCodina <- function(DiffNet, title, highlight, tau, red = F, DEG = 1){
  XNet =  graph_from_data_frame(DiffNet, directed = FALSE)
  Cols <- c(a = "darkgreen",g.Dm11 = "#ffbe0b",g.Dm8 = "#44b9d4",g.DmDRA1 = "#fd72b3",g.DmDRA2 = "#7f32ec",
               g.Dm11.Dm8 = "#A2BC70",g.Dm8.DmDRA1 = "#A196C4",g.Dm8.DmDRA2 = "#6276E0",g.Dm11.DmDRA1 = "#FE985F",
               g.Dm11.DmDRA2 = "#BF787C",g.DmDRA1.DmDRA2 = "#BE52D0",b = "red4", not_specific="darkgreen",
               g.Dm11.Dm8.DmDRA1 = "#FE8589",g.Dm11.DmDRA1.DmDRA2 = "#DD5F41",g.Dm11.Dm8.DmDRA1 = "#B19A76",
               g.Dm8.DmDRA1.DmDRA2 = "#9479E5",g.Dm11.Dm8.DmDRA2 = "#A07EC7")


  #ChooseColor <- names(GenCols)[names(GenCols) %in% highlight]
  EdgeCols <- Cols[highlight]

  Hubs <- names(degree(XNet))[degree(XNet) >= quantile(degree(XNet), prob = 0.9)]
  Hubs_selfdef <- names(degree(XNet))[degree(XNet) > DEG]


  V(XNet)$shape <- 'circle'
  V(XNet)$color <- "black"

  # Fix: index EdgeCols by edge attribute name so each edge gets the right colour
  ColorEdges <- ifelse(E(XNet)$phi_tilde %in% names(EdgeCols),
                       EdgeCols[E(XNet)$phi_tilde], "grey")

  NodesCat       <- tau[tau$Node %in% V(XNet)$name, ]


  NodesReordered <- NodesCat[match(V(XNet)$name, NodesCat$Node), ]
  XNet           <- set_vertex_attr(XNet, "NodesCat", value = NodesReordered$Specific_network)

  if (length(NodesCat) > 1 && length(V(XNet)$NodesCat) > 0){
    ColorVertices <- ifelse(V(XNet)$NodesCat %in% names(EdgeCols),EdgeCols[V(XNet)$NodesCat], "black")
  } else{
    ColorVertices <- "black"
    }


  circle_layout <- layout_in_circle(XNet, order = rev(order(V(XNet)$name)))

  #labelsVertex <- if (red == T) ifelse(V(XNet)$name %in% Hubs, V(XNet)$name, NA) else V(XNet)$name
  labelsVertex <- if (red == T) ifelse(V(XNet)$name %in% Hubs, V(XNet)$name, NA) else ifelse(V(XNet)$name %in% Hubs_selfdef, V(XNet)$name, NA)


  # Node counts per highlight category (using Specific_network, consistent with set_vertex_attr)
  NodeCounts <- sapply(highlight, function(h)
    sum(sub("^g\\.", "", NodesReordered$Specific_network) == sub("^g\\.", "", h), na.rm = TRUE))
    #sum(NodesReordered$Specific_network == h, na.rm = TRUE))

  # Link counts per highlight category (edges whose phi_tilde matches each category)
  LinkCounts <- sapply(highlight, function(h)
    sum(E(XNet)$phi_tilde == h, na.rm = TRUE))

  # Build legend entries -------------------------------------------------------
  legend_labels <- c(
    paste0("Total nodes: ", length(V(XNet)$name)),
    paste0("Total links: ", length(E(XNet))),
    paste0(highlight, "  nodes: ", NodeCounts, "  |  links: ", LinkCounts)
  )
  legend_colors <- c("black", "grey", EdgeCols)   # 2 summary rows + one per highlight
  # ----------------------------------------------------------------------------

  .doPlot <- function() {
    plot(XNet,
         vertex.size        = degree(XNet) / 10, #ifelse(degree(XNet) >= quantile(degree(XNet),prob=0.9) , 7, 3 ),
         vertex.label.dist  = 1.5,
         vertex.color       = ColorVertices,
         vertex.label       = labelsVertex,
         edge.width         = 1,
         edge.color         = ColorEdges,
         layout             = circle_layout,
         vertex.label.color = "black",
         main               = title)
    legend("topright",
           legend = legend_labels,
           pch    = 21,
           col    = "black",
           pt.bg  = legend_colors,
           pt.cex = 1.2,
           cex    = 0.8,
           bty    = "n",
           ncol   = 1)
  }

  .doPlot()

  svg(paste0("DiffNet_", title, ".svg"), width = 12, height = 8)
  .doPlot()
  dev.off()
}


ClusterNodes <- function(DiffNet, TF, tau) {
  Nodes <- rbind(data.frame(Node = DiffNet$Node.1, phi = DiffNet$phi, phi_tilde = DiffNet$phi_tilde),
                 data.frame(Node = DiffNet$Node.2, phi = DiffNet$phi, phi_tilde = DiffNet$phi_tilde))

  tabPhi       <- reshape2::dcast(Nodes, Node ~ phi,       fun.aggregate = length, value.var = "phi_tilde")
  tabPhi_tilde <- reshape2::dcast(Nodes, Node ~ phi_tilde, fun.aggregate = length, value.var = "phi_tilde")

  NewTab <- tabPhi_tilde[,c(2:ncol(tabPhi_tilde))]
  tabPhi$category <- colnames(NewTab)[max.col(NewTab)]
  tabPhi$degree <- rowSums(NewTab)
  tabPhi$TF <- tabPhi$Node %in% TF
  tabPhi$specificity <- tau$Specific_network[tau$Node %in% tabPhi$Node]

  Out <- data.frame(Node = tabPhi$Node,
                    Phi = tabPhi$category,
                    Degree = tabPhi$degree,
                    TF = tabPhi$TF,
                    specificity = tabPhi$specificity, stringsAsFactors = F)
  write.csv(Out, "DiffNet_Nodes_information.csv", row.names = F )

  return(Out)

} #output table
AnalyzeCodinaNetwork <- function(DiffNet, name, tau, SymbolsAllGenes, TFs){
  XNet =  graph_from_data_frame(DiffNet, directed = FALSE)
  #general network description
  Hubs <- names(degree(XNet))[degree(XNet) >= quantile(degree(XNet),prob=0.9) ]
  #write.table(Hubs, paste0("DiffNet_Hubs_",as.character(name),".txt"),row.names = F,col.names = F, quote = F )
  #numberOfModules <- modules %>% length()
  numberOfNodes <- vcount(XNet)
  numberOfLinks <- ecount(XNet)
  numberOfCategories <- E(XNet)$phi_tilde %>% unique() %>% length()
  Categories <- table(E(XNet)$phi_tilde) %>% as.data.frame()
  colnames(Categories) <- c("category", "# links")
  Categories <- as.data.frame(Categories)
  #write.csv(Categories,paste0("DiffNet_Categories_",as.character(name),".csv"),row.names = F )

  Nodes <- SymbolsAllGenes[SymbolsAllGenes$Gene_name %in% V(XNet)$name,]
  colnames(Nodes) <- c("ID","Node")
  #print(Nodes)
  #HH <- SymbolsAllGenes[which(SymbolsAllGenes$Gene_name %in% V(XNet)$name),]
  NodesSpec <- tau[tau$Node %in% Nodes$Node,]
  #print(NodesSpec)
  D <- degree(XNet) %>% as.data.frame()
  D <- tibble::rownames_to_column(D, "Node")
  colnames(D) <- c("Node","Degree")
  #print(D)
  FinalNodes <- reduce(list(NodesSpec, Nodes, D), full_join, by = "Node" )

  #FinalNodes <- full_join(NodesSpec,Nodes, D, by = "node" )
  #print(FinalNodes)
  FinalNodes <- FinalNodes %>% select(Node,ID,Specific_network, Degree)
  FinalNodes$TF <- FinalNodes$Node %in% TFs
  FinalNodes$Hubs <- FinalNodes$Node %in% Hubs

  #write.table(V(XNet)$name, paste0("Nodes_",as.character(name),".txt"), row.names = F, col.names = F, quote = F )
  write.csv(FinalNodes, paste0("Result_",as.character(name),".csv"), row.names = F)
  #write.csv(Categories,paste0("DiffNet_Categories_",as.character(name),".csv"),row.names = F )
  #NetRes <- cbind(Net=name, Nodes=numberOfNodes,Links=numberOfLinks,Category=numberOfCategories,Hubs=length(Hubs))
  #NetRes <- data.frame(NetRes,stringsAsFactors = F)
  #is(NetRes)
  #write.csv(NetRes, paste0("DiffNetRes_",as.character(name),".csv"), row.names = F )
  #print(length(modules))

  return(FinalNodes)
} #output tabl




#colorCode
EdgeCols <- c(
  a = "darkgreen",
  g.Dm11 = "#ffbe0b",
  g.Dm8 = "#44b9d4",
  g.DmDRA1 = "#fd72b3",
  g.DmDRA2 = "#7f32ec",
  g.Dm11.Dm8 = "#A2BC70",
  g.Dm8.DmDRA1 = "#A196C4",
  g.Dm8.DmDRA2 = "#6276E0",
  g.Dm11.DmDRA1 = "#FE985F",
  g.Dm11.DmDRA2 = "#BF787C",
  g.DmDRA1.DmDRA2 = "#BE52D0",
  g.Dm11.Dm8.DmDRA1 = "#FE8589",
  g.Dm11.DmDRA1.DmDRA2 = "#DD5F41",
  g.Dm11.Dm8.DmDRA1 = "#B19A76",
  g.Dm8.DmDRA1.DmDRA2 = "#9479E5",
  g.Dm11.Dm8.DmDRA2 = "#A07EC7")

