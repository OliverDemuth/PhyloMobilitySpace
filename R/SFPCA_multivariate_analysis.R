## ==== set directory and clear environment ==== ##

rm(list=ls())	# clear memory

path = "/Users/itz/Documents/Cambridge/PhD/Data_Chapter_03/Submission/Dataset/Output"
setwd(path)
oldPar <- par(no.readonly = TRUE) # clean par to reset plotting


## ==== load the required packages ==== ##

require( rgl )
require( ape )
require( phytools )
require( phylogram )
require( RColorBrewer )
require( mvMORPH )
require( RRPP )
require( abind )
require( viridis )
require( plotrix )
require( clootl )


## ==== custom functions ==== ##

# Calculation of phylogenetic signal eigenvalues and test statistics # Keigen from Mitteroecker et al., 2025
center <- RRPP:::center
Cov.proj <- RRPP:::Cov.proj
perm.index <- RRPP:::perm.index
pval <- RRPP:::pval
effect.size <- RRPP:::effect.size
fast.solve <- RRPP:::fast.solve
Keigen <- function(Y, tree = NULL, Cov = NULL,
                   GLS.center = FALSE, unit.tree = TRUE,
                   lambda = 1, test = TRUE,
                   iter = 999, seed = NULL){
  Y <- center(as.matrix(Y))
  n <- NROW(Y)
  if(is.null(tree) && is.null(Cov))
    stop("Either a tree or covariance matrix is needed.\n",
         call. = FALSE)
  if(is.null(Cov))
    Cov <- vcv(tree)
  Cov.nms <- rownames(Cov)
  if(unit.tree) {
    if(length(unique(diag(Cov))) == 1)
      Cov <- Cov <- Cov / Cov[1,1] else {
        D <- diag(1 / sqrt(diag(Cov)))
        Cov <- D %*% Cov %*% D
        D <- NULL
      }
    dimnames(Cov) <- list(Cov.nms, Cov.nms)
  }
  if(lambda != 1) {
    if(lambda < 0 || lambda > 1)
      stop("lambda must be between 0 and 1\n",
           call. = FALSE)
    D <- diag(diag(Cov))
    Cov <- lambda * (Cov - D) + D
  }
  Pcov <- Cov.proj(Cov, id = rownames(Y))
  TY <- as.matrix(Pcov %*% Y)
  X <- matrix(1, nrow(Y))
  TX <- as.matrix(Pcov %*% X)
  fit <- lm.fit(TX, TY)
  R <- if(GLS.center) Y - X %*% fit$coefficients else Y
  MSE0 <- crossprod(R)
  MSE <- crossprod(fit$residuals)
  K <- fast.solve(MSE) %*% MSE0
  eig.ob <- eigen(K)
  if(test){
    ind <- perm.index(n = n, iter = iter, block = NULL, seed = seed)
    eigs <- lapply(1:length(ind), function(j){
      Yj <- as.matrix(as.matrix(Y)[ind[[j]], ])
      rownames(Yj) <- rownames(Pcov)
      TYj <- as.matrix(Pcov %*% Yj)
      fitj <- lm.fit(TX, TYj)
      if(GLS.center){
        Rj <- Yj - X %*% fitj$coefficients
        MSE0j <- crossprod(Rj)
      } else MSE0j <- MSE0
      MSEj <- crossprod(fitj$residuals)
      Kj <- fast.solve(MSEj) %*% MSE0j
      eigj<- eigen(Kj, only.values = TRUE)$values
      eigj
    })
    minp <- min(sapply(eigs, function(x) length(x)))
    eigs <- sapply(eigs, function(x) x[1:minp])
  } else eigs <- NULL
  if(!is.null(eigs)) {
    Kmult <- sapply(1:length(ind), function(j){
      Yj <- as.matrix(as.matrix(Y)[ind[[j]], ])
      rownames(Yj) <- rownames(Y)
      TYj <- as.matrix(Pcov %*% Yj)
      fitj <- lm.fit(TX, TYj)
      if(GLS.center){
        Rj <- Yj - X %*% fitj$coefficients
        MSE0j <- crossprod(Rj)
      } else MSE0j <- MSE0
      MSEj <- crossprod(fitj$residuals)
      sum(MSE0j^2) / sum(MSEj^2)
    })
  } else Kmult <- sum(MSE0^2) / sum(MSE^2)
  if(!is.null(eigs)){
    traceK <- apply(eigs, 2, sum)
    detK <- apply(eigs, 2, prod)
  } else {
    traceK <- sum(eig.ob$values)
    detK <- prod(eig.ob$values)
  }
  out <- list(eig.ob = eig.ob, rand.eigen.values = eigs,
              traceK = traceK, detK = detK, Kmult = Kmult)
  class(out) <- "Keigen"
  out
}


## ==== load trees ==== ##

extantTaxa <- c("Eudromia_elegans", "Alectoris_rufa", "Oxyura_vittata", "Columba_oenas",
                "Haematopus_ostralegus", "Xema_sabini",  "Puffinus_puffinus", "Pelecanoides_urinatrix",
                "Accipiter_nisus","Strix_aluco","Pica_pica")

numSims <- 100

# sample clootl birds of the world tree                  
Extant.phy <- sampleTrees(species = gsub("_"," ",extantTaxa), # replace underscores with spaces for tips
                          version = "1.5",
                          count = numSims,
                          data_path = paste(path,"/AvesData-main"))

#Extant.phy <- read.tree("data_tree.tre") # load in Stiller et al. 2024 tree
#Extant.phy$root.time <- max(nodeHeights(Extant.phy))

## ==== load SFPCA data ==== ##

PCA_table <- read.csv("Shoulder_PC_scores.csv", header = T)
rowNames <- PCA_table$Row
PCA_table <- as.data.frame(PCA_table[,c(2:11)])
rownames(PCA_table) <- rowNames
specimens <- rownames(PCA_table)[c(1:11)]

# extract PC scores from data
scores <- PCA_table[c(1:11),]
rownames(scores) <- specimens
scores <- scores[Extant.phy[[1]]$tip.label,]


## ==== run mvgls to get ancestral scores ==== ##

minGICIdx <- array(data = NA, dim = c(numSims))
lambdas <- array(data = NA, dim = c(numSims))
ancAllGICs <- array(data = NA, dim = c(numSims,4))
ancdGICS <- array(data = NA, dim = c(numSims,4))

models <- c(0,0,0,0)
names(models) <- c("BM","EB","OU","lambda")

anc_arr <- array(data = NA, dim = c(Extant.phy[[1]]$Nnode,ncol(scores),numSims))
dimnames(anc_arr)[[ 1 ]] <- c(12:21)
dimnames(anc_arr)[[ 2 ]] <- colnames(scores)
dimnames(anc_arr)[[ 3 ]] <- c(1:numSims)

set.seed(42)

for (i in 1:numSims){
  
  # fit data to phylogeny based on best supported model
  ancFitBM <- mvgls(as.matrix(scores) ~ 1,
                    tree = Extant.phy[[i]], # get subtree
                    REML = TRUE,
                    model = 'BM',
                    method = 'PL-LOOCV',
                    penalty = 'RidgeArch',
                    error = FALSE)
  ancFitEB <- mvgls(as.matrix(scores) ~ 1,
                    tree = Extant.phy[[i]], # get subtree
                    REML = TRUE,
                    model = 'EB',
                    method = 'PL-LOOCV',
                    penalty = 'RidgeArch',
                    error = FALSE)
  ancFitOU <- mvgls(as.matrix(scores) ~ 1,
                    tree = Extant.phy[[i]], # get subtree
                    REML = TRUE,
                    model = 'OU',
                    method = 'PL-LOOCV',
                    penalty = 'RidgeArch',
                    error = FALSE)
  ancFitLA <- mvgls(as.matrix(scores) ~ 1,
                    tree = Extant.phy[[i]], # get subtree
                    REML = TRUE,
                    model = 'lambda',
                    method = 'PL-LOOCV',
                    penalty = 'RidgeArch',
                    error = FALSE)
  
  lambdas[i] <- ancFitLA$param
  
  # get best model fit
  fits <- list(ancFitBM,ancFitEB,ancFitOU,ancFitLA)
  suppressWarnings(
    GICs <- list(GIC(ancFitBM), GIC(ancFitEB),GIC(ancFitOU),GIC(ancFitLA))
  )
  minGIC <- as.numeric(do.call(cbind.data.frame, lapply(GICs,'[[',2)))
  minGICIdx[i] <- which.min(minGIC) # get index of best model (smallest GIC)
  ancAllGICs[i,] <- as.numeric(do.call(cbind.data.frame, lapply(GICs,'[[',2)))
  ancdGICS[i,] <- ancAllGICs[i,] - minGIC[minGICIdx[i]]
  
  bestFit <- fits[[minGICIdx[i]]]
  
  # increase counter for the best model
  models[[minGICIdx[i]]] <- models[[minGICIdx[i]]]+1
  
  # estimate ancestral scores
  anc_scores <- ancestral(bestFit)
  rownames(anc_scores) <- c(12:21)
  
  anc_arr[,,i] <- anc_scores
}

# get proportion of models
models_prop <- models/numSims


# extract GIC statistics
ancdGICS
ancqGICS <- round(apply(ancdGICS, 2, quantile, probs = c(0.025, 0.975),na.rm = TRUE),digits=3)
ancmGICs <- round(apply(ancAllGICs, 2, mean),digits=3)
ancsGICs <- round(apply(ancAllGICs, 2, sd),digits=3)

for (i in 1:length(ancmGICs)){
  cat(paste(sprintf("%.3f",ancmGICs[i]),"±",sprintf("%.3f",ancsGICs[i])),"\n")
}

for (i in 1:dim(ancqGICS)[2]){
  cat(paste(sprintf("%.3f",ancqGICS[1,i]),"-",sprintf("%.3f",ancqGICS[2,i])),"\n")
}


shoulder_PCA <- list(x = scores,
                     d = PCA_table[12,],
                     s = PCA_table[13,],
                     anc = anc_arr,
                     anc_mean = apply(anc_arr,c(1,2), mean),
                     anc_sd = apply(anc_arr,c(1,2), sd))

# plot sfPCA
PCA_colours <- c('#5fbfa2',
                 '#0a815f',
                 '#18674d',
                 '#3a6b73',
                 '#1f7a8b',
                 '#6a8497',
                 '#88a6bf',
                 '#cbb168',
                 '#d76634',
                 '#f39423',
                 '#8c1b22')

# plot PC1 vs PC2
phylomorphospace(Extant.phy[[1]], 
                 shoulder_PCA$x[,c(1,2)],
                 shoulder_PCA$anc[,c(1,2),1],
                 label="off",
                 xlab = paste("sfPC 1: ",round(shoulder_PCA$s[1]*100,2),"%", sep=""),
                 ylab = paste("sfPC 2: ",round(shoulder_PCA$s[2]*100,2),"%", sep=""),
                 node.size=c(0,0),
                 xlim = c(min(shoulder_PCA$x[,1]),max(shoulder_PCA$x[,1])),
                 ylim = c(min(shoulder_PCA$x[,2]),max(shoulder_PCA$x[,2])),
                 control = list(col.edge = setNames(rep(make.transparent("#bebebe",0.1),dim(Extant.phy[[1]]$edge)[1]), as.character(Extant.phy[[1]]$edge[,2]))),
                 add = F)
for (i in 2:numSims){
  phylomorphospace(Extant.phy[[i]], 
                   shoulder_PCA$x[,c(1,2)],
                   shoulder_PCA$anc[,c(1,2),i],
                   label="off",
                   node.size=c(0,0),
                   control = list(col.edge = setNames(rep(make.transparent("#bebebe",0.1),dim(Extant.phy[[i]]$edge)[1]), as.character(Extant.phy[[i]]$edge[, 2]))),
                   add = TRUE)
}
phylomorphospace(Extant.phy[[1]], 
                 shoulder_PCA$x[,c(1,2)],
                 shoulder_PCA$anc_mean[,c(1,2)],
                 label="off",
                 node.size=c(0.75,0.75),
                 add = T)
abline(h=0, col="gray")
abline(v=0, col="gray")
points(shoulder_PCA$x[,c(1,2)],col = PCA_colours, pch = 19, cex = 1)

# plot PC1 vs PC3
phylomorphospace(Extant.phy[[1]], 
                 shoulder_PCA$x[,c(1,3)],
                 shoulder_PCA$anc[,c(1,3),1],
                 label="off",
                 xlab = paste("sfPC 1: ",round(shoulder_PCA$s[1]*100,2),"%", sep=""),
                 ylab = paste("sfPC 3: ",round(shoulder_PCA$s[3]*100,2),"%", sep=""),
                 node.size=c(0,0),
                 xlim = c(min(shoulder_PCA$x[,1]),max(shoulder_PCA$x[,1])),
                 ylim = c(min(shoulder_PCA$x[,3]),max(shoulder_PCA$x[,3])),
                 control = list(col.edge = setNames(rep(make.transparent("#bebebe",0.1),dim(Extant.phy[[1]]$edge)[1]), as.character(Extant.phy[[1]]$edge[, 2]))),
                 add = F)
for (i in 2:numSims){
  phylomorphospace(Extant.phy[[i]], 
                   shoulder_PCA$x[,c(1,3)],
                   shoulder_PCA$anc[,c(1,3),i],
                   label="off",
                   node.size=c(0,0),
                   control = list(col.edge = setNames(rep(make.transparent("#bebebe",0.1),dim(Extant.phy[[i]]$edge)[1]), as.character(Extant.phy[[i]]$edge[, 2]))),
                   add = TRUE)
}
phylomorphospace(Extant.phy[[1]], 
                 shoulder_PCA$x[,c(1,3)],
                 shoulder_PCA$anc_mean[,c(1,3)],
                 label="off",
                 node.size=c(0.75,0.75),
                 add = T)
abline(h=0, col="gray")
abline(v=0, col="gray")
points(shoulder_PCA$x[,c(1,3)],col = PCA_colours, pch = 19, cex = 1)

# get mean tree
Extant_mean.phy <- Extant.phy[[1]]
num_tips <- length(Extant_mean.phy$tip.label)

# extract branching times
all_ages <- sapply(Extant.phy, branching.times)

# this calculates the exact statistical median across all 100 trees for every node
median_node_ages <- apply(all_ages, 1, median)

# Set tip heights to 0 (assuming an ultrametric tree of living species)
tip_ages <- setNames(rep(0, num_tips), 1:num_tips)
all_median_heights <- c(tip_ages, median_node_ages)

# get branch lengths
parent_nodes <- Extant_mean.phy$edge[, 1]
child_nodes  <- Extant_mean.phy$edge[, 2]
Extant_mean.phy$edge.length <- all_median_heights[parent_nodes] - all_median_heights[child_nodes]

Extant_mean.phy$root.edge <- 0
Extant_mean.phy$root.time <- max(nodeHeights(Extant_mean.phy))

Extant_mean.phy <- rotateNodes(Extant_mean.phy, c(10+length(Extant_mean.phy$tip.label))) # rotate Node 10 (Alectoris and Oxyura)

plot(Extant_mean.phy)
#nodelabels(c(1:Extant_mean.phy$Nnode))
axisPhylo()

# extract active graphic device coordinates generated by plotTree
plot_obj <- get("last_plot.phylo", envir = .PlotPhyloEnv)
num_tips <- length(Extant_mean.phy$tip.label)
num_nodes <- Extant_mean.phy$Nnode

# loop over the nodes and plot the actual distribution density lines
for(i in 1:num_nodes) {
  # Node tracking indices (Internal nodes in 'ape' start immediately after tips)
  node_id <-  num_tips + i
  node_ages <- all_ages[i, ]
  
  # get the empirical probability distribution for this specific node
  d <- density(node_ages) #, from = obs_min, to = obs_max)
  
  # get y (vertical placement) of the node from the active plot
  node_y <- plot_obj$yy[node_id]
  
  # scale distributions so they look proportionate and fit within node spaces
  scale_y <- (d$y / max(d$y)) * 0.35        
  
  # Draw the custom density profile line hovering neatly above the node
  lines(max(nodeHeights(Extant_mean.phy))-d$x, # get divergence times into plot coordinates 
        node_y + scale_y, col = "#bebebe", lwd = 2)
}
abline(v=(Extant_mean.phy$root.time-66.043), col="gray") # plot K/Pg

# plot spherical distance matrix
Phy.dendro <- as.dendrogram.phylo(Extant_mean.phy)
PCA.dist <- dist(shoulder_PCA$x)
dist.mat <- as.matrix(PCA.dist)
dist.mat <- t(dist.mat[order(match(rownames(dist.mat), Extant_mean.phy$tip.label)),])
dist.mat <- dist.mat[order(match(rownames(dist.mat), Extant_mean.phy$tip.label)),]

heatmap(as.matrix(dist.mat),Rowv = NA, Colv = NA, symm = TRUE,col=rev(colorRampPalette(brewer.pal(9,"RdYlBu"))(40)))

par(mar=c(0.1, 0.1, 0.1, 0.1))
phylo.heatmap(Extant_mean.phy,shoulder_PCA$x[,1:dim(shoulder_PCA$x)[2]],
              standardize=F,fsize=c(0.7,0.7,0.7),
              pts=FALSE,split=c(0.5,0.5),
              colors = rev(colorRampPalette(brewer.pal(9,"YlGnBu"))(40)),
              mar=rep(0.1,4))
par(oldPar)


## ==== check for correlations along sfPC axes ==== ##

# get SFP measures
SFP_data <- read.csv("Shoulder_geometric_measures.csv", header = T)

SFP_rows <- c("Eudromia_elegans", "Pica_pica", "Pelecanoides_urinatrix", "Oxyura_vittata", 
              "Puffinus_puffinus","Haematopus_ostralegus", "Alectoris_rufa", "Columba_oenas",
              "Xema_sabini","Accipiter_nisus","Strix_aluco")

SFP_data <- as.data.frame(SFP_data[,c(2:ncol(SFP_data))])
rownames(SFP_data) <- SFP_rows
SFP_data <- SFP_data[Extant.phy[[1]]$tip.label,]

# plot SFP size measures
par(mfrow=c(3,4))
par(mar=c(2.5,2.5,1.5,0.5))

for (i in 1:3){
  
  # get correlation between sfPC axes and size measures
  plot(SFP_data$Vol,shoulder_PCA$x[,i],col = PCA_colours, pch = 19, cex = 1)
  lmV <- lm(shoulder_PCA$x[,i]~SFP_data$V)
  lmVstats <- summary(lmV)
  abline(lmV, col="#bebebe")
  if (ceiling(log10(lmVstats$coefficients[2,4])) < -2) {
    legend("bottomright",c(as.expression(bquote(R^2 ~ '= ' ~ .(round(lmVstats$r.squared,digits=3)))), bquote('p < 1' * e^.(ceiling(log10(lmVstats$coefficients[2,4]))))), bty = "n")
  } else{
    legend("bottomright",c(as.expression(bquote(R^2 ~ '= ' ~ .(round(lmVstats$r.squared,digits=3)))), bquote('p =' ~ .(round((lmVstats$coefficients[2,4]),digits=3)))), bty = "n")
  }
  
  plot(SFP_data$Ax,shoulder_PCA$x[,i],col = PCA_colours, pch = 19, cex = 1)
  lmX <- lm(shoulder_PCA$x[,i]~SFP_data$Ax)
  lmXstats <- summary(lmX)
  abline(lmX, col="#bebebe")
  if (ceiling(log10(lmXstats$coefficients[2,4])) < -2) {
    legend("bottomright",c(as.expression(bquote(R^2 ~ '= ' ~ .(round(lmXstats$r.squared,digits=3)))), bquote('p < 1' * e^.(ceiling(log10(lmXstats$coefficients[2,4]))))), bty = "n")
  } else{
    legend("bottomright",c(as.expression(bquote(R^2 ~ '= ' ~ .(round(lmXstats$r.squared,digits=3)))), bquote('p =' ~ .(round((lmXstats$coefficients[2,4]),digits=3)))), bty = "n")
  }
  
  plot(SFP_data$Ay,shoulder_PCA$x[,i],col = PCA_colours, pch = 19, cex = 1)
  lmY <- lm(shoulder_PCA$x[,i]~SFP_data$Ay)
  lmYstats <- summary(lmY)
  abline(lmY, col="#bebebe")
  if (ceiling(log10(lmYstats$coefficients[2,4])) < -2) {
    legend("bottomright",c(as.expression(bquote(R^2 ~ '= ' ~ .(round(lmYstats$r.squared,digits=3)))), bquote('p < 1' * e^.(ceiling(log10(lmYstats$coefficients[2,4]))))), bty = "n")
  } else{
    legend("bottomright",c(as.expression(bquote(R^2 ~ '= ' ~ .(round(lmYstats$r.squared,digits=3)))), bquote('p =' ~ .(round((lmYstats$coefficients[2,4]),digits=3)))), bty = "n")
  }
  
  plot(SFP_data$Az,shoulder_PCA$x[,i],col = PCA_colours, pch = 19, cex = 1)
  lmZ <- lm(shoulder_PCA$x[,i]~SFP_data$Az)
  lmZstats <- summary(lmZ)
  abline(lmZ, col="#bebebe")
  if (ceiling(log10(lmZstats$coefficients[2,4])) < -2) {
    legend("bottomright",c(as.expression(bquote(R^2 ~ '= ' ~ .(round(lmZstats$r.squared,digits=3)))), bquote('p < 1' * e^.(ceiling(log10(lmZstats$coefficients[2,4]))))), bty = "n")
  } else{
    legend("bottomright",c(as.expression(bquote(R^2 ~ '= ' ~ .(round(lmZstats$r.squared,digits=3)))), bquote('p =' ~ .(round((lmZstats$coefficients[2,4]),digits=3)))), bty = "n")
  }
}



# plot SFP anisotropy measures
par(mfrow=c(3,3))
par(mar=c(2.5,2.5,1.5,0.5))

for (i in 1:3){
  
  # get correlation between sfPC axes and anisotropy per axis
  plot(SFP_data$Kx,shoulder_PCA$x[,i],col = PCA_colours, pch = 19, cex = 1)
  lmX <- lm(shoulder_PCA$x[,i]~SFP_data$Kx)
  lmXstats <- summary(lmX)
  abline(lmX, col="#bebebe")
  if (ceiling(log10(lmXstats$coefficients[2,4])) < -2) {
    legend("bottomright",c(as.expression(bquote(R^2 ~ '= ' ~ .(round(lmXstats$r.squared,digits=3)))), bquote('p < 1' * e^.(ceiling(log10(lmXstats$coefficients[2,4]))))), bty = "n")
  } else{
    legend("bottomright",c(as.expression(bquote(R^2 ~ '= ' ~ .(round(lmXstats$r.squared,digits=3)))), bquote('p =' ~ .(round((lmXstats$coefficients[2,4]),digits=3)))), bty = "n")
  }
  plot(SFP_data$Ky,shoulder_PCA$x[,i],col = PCA_colours, pch = 19, cex = 1)
  lmY <- lm(shoulder_PCA$x[,i]~SFP_data$Ky)
  lmYstats <- summary(lmY)
  abline(lmY, col="#bebebe")
  if (ceiling(log10(lmYstats$coefficients[2,4])) < -2) {
    legend("bottomright",c(as.expression(bquote(R^2 ~ '= ' ~ .(round(lmYstats$r.squared,digits=3)))), bquote('p < 1' * e^.(ceiling(log10(lmYstats$coefficients[2,4]))))), bty = "n")
  } else{
    legend("bottomright",c(as.expression(bquote(R^2 ~ '= ' ~ .(round(lmYstats$r.squared,digits=3)))), bquote('p =' ~ .(round((lmYstats$coefficients[2,4]),digits=3)))), bty = "n")
  }
  
  plot(SFP_data$Kz,shoulder_PCA$x[,i],col = PCA_colours, pch = 19, cex = 1)
  lmZ <- lm(shoulder_PCA$x[,i]~SFP_data$Kz)
  lmZstats <- summary(lmZ)
  abline(lmZ, col="#bebebe")
  if (ceiling(log10(lmZstats$coefficients[2,4])) < -2) {
    legend("bottomright",c(as.expression(bquote(R^2 ~ '= ' ~ .(round(lmZstats$r.squared,digits=3)))), bquote('p < 1' * e^.(ceiling(log10(lmZstats$coefficients[2,4]))))), bty = "n")
  } else{
    legend("bottomright",c(as.expression(bquote(R^2 ~ '= ' ~ .(round(lmZstats$r.squared,digits=3)))), bquote('p =' ~ .(round((lmZstats$coefficients[2,4]),digits=3)))), bty = "n")
  }
}

par(oldPar)


## ==== get multivariate phylogenetic signal ==== ##

PCA_90 <- shoulder_PCA$x[,c(1:min(which(cumsum(t(shoulder_PCA$s)) >= 0.90)))] # get data explaining >90% of variation

Kscores <- array(data = NA, dim = c(5,ncol(PCA_90),numSims))
dimnames(Kscores)[[1]] <- c("Eigenvalue","norm eig","mean perm","Z","p")
dimnames(Kscores)[[2]] <- paste(rep("Kcomp",ncol(PCA_90)),as.character(c(1:ncol(PCA_90))),sep='')
Kstats <- array(data=NA,dim=c(3,3,numSims))
dimnames(Kstats)[[1]] <- c("KA","KG","Kmult")
dimnames(Kstats)[[2]] <- c("stat","Z","p")
KA_scores <- array(data = NA, dim = c(dim(PCA_90),numSims))
dimnames(KA_scores)[[1]] <- rownames(PCA_90)
dimnames(KA_scores)[[2]] <- colnames(PCA_90)

Kperms <- array(data = NA, dim = c(ncol(PCA_90),1000,numSims))
prop_KA <- array(data =NA,dim=c(numSims,ncol(PCA_90)))

set.seed(42)

for (i in 1:numSims){
  
  Kobs <- Keigen(PCA_90,Extant.phy[[i]],test=F,lambda=lambdas[i]) # observed data
  Kperm <- Keigen(PCA_90,Extant.phy[[i]],test=T,GLS.center = F,lambda=lambdas[i]) # simulated data
  
  # get K components
  K_perm_mean <- apply(Kperm$rand.eigen.values,1,mean)
  Kscores[1,,i] <- Kobs$eig.ob$values # actual scores
  Kscores[2,,i] <- Kobs$eig.ob$values/K_perm_mean # normalised scores
  Kscores[3,,i] <- K_perm_mean
  Kscores[4,,i] <- (Kobs$eig.ob$values - apply(Kperm$rand.eigen.values,1,mean)) / apply(Kperm$rand.eigen.values,1,sd) # Z
  Kscores[5,,i] <- sapply(1:length(Kobs$eig.ob$values), function(i){(sum(Kperm$rand.eigen.values[i, ] >= Kobs$eig.ob$values[i]) + 1) /(ncol(Kperm$rand.eigen.values) + 1)}) # p-value
  
  # get K permutations
  Kperms[,,i] <- Kperm$rand.eigen.values/K_perm_mean
  
  # get KA
  KA_obs  <- Kobs$traceK / length(Kobs$eig.ob$values)
  KA_perm <- Kperm$traceK / length(Kperm$eig.ob$values)
  Kstats[1,1,i] <- KA_obs
  Kstats[1,2,i] <- (KA_obs - mean(KA_perm)) / sd(KA_perm)
  Kstats[1,3,i] <- (sum(KA_perm >= KA_obs) + 1) / (length(KA_perm) + 1)
  
  # get KG
  KG_obs  <- Kobs$detK^(1/length(Kobs$eig.ob$values))
  KG_perm <- Kperm$detK^(1/length(Kperm$eig.ob$values))
  Kstats[2,1,i] <- KG_obs
  Kstats[2,2,i] <- (KG_obs - mean(KG_perm)) / sd(KG_perm)
  Kstats[2,3,i] <- (sum(KG_perm >= KG_obs) + 1) / (length(KG_perm) + 1)
  
  # get Kmult
  Kstats[3,1,i] <- Kobs$Kmult
  Kstats[3,2,i] <- (Kobs$Kmult - mean(Kperm$Kmult)) / sd(Kperm$Kmult)
  Kstats[3,3,i] <- (sum(Kperm$Kmult >= Kobs$Kmult) + 1)/(length(Kperm$Kmult) + 1)
  
  scores_KA <- as.matrix(PCA_90) %*% Kobs$eig.ob$vectors
  var_KA <- diag(var(scores_KA))          # variance along K_A axis
  total_var <- sum(shoulder_PCA$d)  # total PCA variance
  
  KA_scores[,,i] <- scores_KA
  
  prop_KA[i,] <- var_KA / total_var # get proportion of phylogenetic signal explaining overall variance

}

Kprop_mean <- round(apply(prop_KA,2,mean),digits=4)
Kprop_SD <- round(apply(prop_KA,2,sd),digits=4)

Kstats_mean <- round(apply(Kstats,c(1,2),mean),digits=3)
Kstats_SD <- round(apply(Kstats,c(1,2),sd),digits=3)

KA_prop_mean <- round(apply(prop_KA,2,mean),digits=3) 
KA_prop_SD <- round(apply(prop_KA,2,sd),digits=3) 

Kperm_mean <- apply(Kperms,1,mean)

Kvals_mean <- round(apply(Kscores,c(1,2),mean),digits=3)
Kvals_SD <- round(apply(Kscores,c(1,2),sd),digits=3)
Ksvals_q <- apply(Kscores, c(1,2), quantile, probs = c(0.025, 0.975))

par(oldPar) # reset par

# create boxplots
Kperms_arr <- matrix(Kperms,c(dim(PCA_90)[2],100*1000))
boxplot(t(Kscores[2,,]*Kperm_mean),ylim=c(min(Kperms*Kperm_mean),max(Kperms*Kperm_mean)))
boxplot(t(Kperms_arr*Kperm_mean),ylim=c(min(Kperms*Kperm_mean),max(Kperms*Kperm_mean)))

# consistently orient taxa in plot
KA_scores_aligned <- KA_scores
for (j in 1:dim(KA_scores)[2]) {
  
  # reference direction for component j
  ref <- apply(KA_scores[,j,], 1, mean)
  
  for (t in 1:dim(KA_scores)[3]) {
    
    # dot product between tree t and reference
    d <- sum(KA_scores[,j,t] * ref)
    
    # flip if necessary
    if (d < 0) {
      KA_scores_aligned[,j,t] <- -KA_scores[,j,t]
    }
  }
}

temp_scores <- matrix(aperm(KA_scores_aligned,c(3,1,2)),nrow=dim(KA_scores)[1]*dim(KA_scores)[3],dim(KA_scores)[2])
KA_scores_mean <- apply(KA_scores_aligned,c(1,2),mean)

# plot K-components
phylomorphospace(Extant.phy[[1]], 
                 KA_scores_aligned[,c(1,2),1],
                 label="off",
                 xlab = paste("K-component 1: ",round(Kprop_mean[1]*100,2), " ± ", round(Kprop_SD[1]*100,2),"%", sep=""),
                 ylab = paste("K-component 2: ",round(Kprop_mean[2]*100,2), " ± ", round(Kprop_SD[2]*100,2),"%", sep=""),
                 node.size=c(0,0),
                 xlim = c(min(temp_scores[,1]),max(temp_scores[,1])),
                 ylim = c(min(temp_scores[,2]),max(temp_scores[,2])),
                 control = list(col.edge = setNames(rep(make.transparent("#bebebe",0.1),dim(Extant.phy[[1]]$edge)[1]), as.character(Extant.phy[[1]]$edge[, 2]))),
                 add = F)
abline(h=0, col="gray")
abline(v=0, col="gray")
for (i in 2:numSims){
  phylomorphospace(Extant.phy[[i]], 
                   KA_scores_aligned[,c(1,2),i],
                   label="off",
                   node.size=c(0,0),
                   control = list(col.edge = setNames(rep(make.transparent("#bebebe",0.1),dim(Extant.phy[[i]]$edge)[1]), as.character(Extant.phy[[i]]$edge[, 2]))),
                   add = TRUE)
}

points(temp_scores[,c(1,2)],col=rep(make.transparent(PCA_colours,0.5),each=numSims),pch=19,cex = 0.7)

# plot convex hulls for each taxon
for (i in 1:dim(KA_scores_aligned)[1]){
  convexHull <- chull(t(KA_scores_aligned[i,c(1,2),]))
  polygon(x = KA_scores_aligned[i,1,][convexHull], y = KA_scores_aligned[i,2,][convexHull],col = paste(PCA_colours[i], "7e",sep=""),border = NA)
}

phylomorphospace(Extant_mean.phy, 
                 KA_scores_mean[,c(1,2)],
                 label="off",
                 xlim = c(min(temp_scores[,1]),max(temp_scores[,1])),
                 ylim = c(min(temp_scores[,2]),max(temp_scores[,2])),
                 node.size=c(0.75,0.75),
                 add=T)
points(KA_scores_mean[,c(1,2)],col = PCA_colours, pch = 19, cex = 1)
points(KA_scores_mean[,c(1,2)],col = "black", pch = 21, cex = 1)


# plot mean K-components
phylomorphospace(Extant_mean.phy, 
                 KA_scores_mean[,c(1,2)],
                 label="off",
                 xlab = paste("K-component 1: ",round(Kprop_mean[1]*100,2),"%", sep=""),
                 ylab = paste("K-component 2: ",round(Kprop_mean[2]*100,2),"%", sep=""),
                 xlim = c(min(KA_scores_mean[,1]),max(KA_scores_mean[,1])),
                 ylim = c(min(KA_scores_mean[,2]),max(KA_scores_mean[,2])),
                 node.size=c(0.75,0.75),
                 add=F)
points(KA_scores_mean[,c(1,2)],col = PCA_colours, pch = 19, cex = 1)
points(KA_scores_mean[,c(1,2)],col = "black", pch = 21, cex = 1)
abline(h=0, col="gray")
abline(v=0, col="gray")

# plot mean K-components vs sfPC3
kcorr <- summary(lm(KA_scores_mean[,1]~shoulder_PCA$x[,3]))
plot(KA_scores_mean[,1],shoulder_PCA$x[,3],pch=19,cex=1,col=PCA_colours,
     xlab = paste("K-component 1: ",round(Kprop_mean[1]*100,2),"%", sep=""),
     ylab = paste("sfPC 3: ",round(shoulder_PCA$s[3]*100,2),"%", sep=""),
     xlim = c(min(KA_scores_mean[,1]),max(KA_scores_mean[,1])),
     ylim = c(min(shoulder_PCA$x[,3]),max(shoulder_PCA$x[,3])))
points(KA_scores_mean[,1],shoulder_PCA$x[,3],col = "black", pch = 21, cex = 1)
abline(h=0, col="gray")
abline(v=0, col="gray")
abline(lm(KA_scores_mean[,1]~shoulder_PCA$x[,3]))
legend("bottomleft",c(as.expression(bquote(R^2 ~ '= ' ~ .(round(kcorr$r.squared,digits=3)))), bquote('p =' ~.(round(kcorr$coefficients[2,4],digits=3)))), bty = "n")

# plot K-scores for individual taxa as box plots
bp <- boxplot(t(KA_scores_aligned[,1,]), plot=FALSE)
plot(temp_scores[,1],rep(shoulder_PCA$x[,3],each=numSims),col=rep(PCA_colours,each=numSims),
     xlab = paste("K-component 1: ",round(Kprop_mean[1]*100,2), " ± ", round(Kprop_SD[1]*100,2),"%", sep=""),
     ylab = paste("sfPC 3: ",round(shoulder_PCA$s[3]*100,2),"%", sep=""),
     cex = 0.0)

for (t in 1:numSims) {
  K_lm <- lm(KA_scores_aligned[,1,t] ~ shoulder_PCA$x[,3])
  K_sum <- summary(K_lm)
  K_corr[1,t] <- K_sum$r.squared
  K_corr[2,t] <- K_sum$coefficients[2,4]
  abline(K_lm,
         col=make.transparent('#bebebe',0.2))
  
  corr_res[,1,t] <- K_sum$residuals
  corr_res[,2,t] <- fitted(K_lm)
  
}

abline(lm(KA_scores_mean[,1]~shoulder_PCA$x[,3]))
bxp(bp, at = shoulder_PCA$x[,3],
    boxfill = PCA_colours,
    horizontal = TRUE,
    add = TRUE,
    outcex = 0.5,
    outcol = make.transparent(PCA_colours,0.5),
    outpch = 19,
    axes = FALSE,
    boxwex = 0.25)

legend("bottomleft",c(as.expression(bquote(R^2 ~ '= ' ~ .(round(apply(K_corr,1,mean)[1],digits=3)) ~ ' ± ' ~ .(round(apply(K_corr,1,sd)[1],digits=3)))), bquote('p =' ~.(round(apply(K_corr,1,mean)[2],digits=3)) ~ ' ± ' ~ .(round(apply(K_corr,1,sd)[2],digits=3)))), bty = "n")


# summary statistics for for phylogenetic signal
KstatsSum <- abind(Kstats,aperm(Kscores[c(1,4,5),,],c(2,1,3)),along = 1)

KStatsMean <- round(rbind(apply(Kstats,c(1,2),mean),t(apply(Kscores[c(1,4,5),,],c(1,2),mean))),digits = 3)
KStatsSD <- round(rbind(apply(Kstats,c(1,2),sd),t(apply(Kscores[c(1,4,5),,],c(1,2),sd))),digits = 3)
Kstats_sig <- c(apply(Kstats[,3,] < 0.05,1,sum),apply(Kscores[5,,] < 0.05,1,sum))/numSims


## ==== run multivariate generalised least squares ==== ##

# load trait data #
traits <- read.csv("Flight_eco.csv", header = T)
traits <- traits[order(match(traits$Binomial_name, Extant.phy[[1]]$tip.label)),]
taxa <- traits$Binomial_name
row.names(traits) <- taxa

mvglsData <- list(bm = setNames(log10(traits$Bodymass^(1/3)),taxa),
                  hc = setNames(log10(traits$HC.mean),taxa),
                  DH = setNames(as.factor(traits$DynamicHovering),taxa),
                  BO = setNames(as.factor(traits$Bounding),taxa),
                  FG = setNames(as.factor(traits$FlapGlide),taxa),
                  TS = setNames(as.factor(traits$ThermalSoaring),taxa),
                  SS = setNames(as.factor(traits$SlopeSoaring),taxa),
                  DS = setNames(as.factor(traits$DynamicSoaring),taxa),
                  ST = setNames(as.factor(traits$Stooping),taxa),
                  FS = setNames(as.factor(traits$FootPropelledSwimming),taxa),
                  WS = setNames(as.factor(traits$WingPropelledSwimming),taxa),
                  BF = setNames(as.factor(traits$BurstFlight),taxa),
                  Y  = as.matrix(shoulder_PCA$x))

# preallocate variables for outputs
mvMANOVA <- list()
errorRate <- c()
PP <- c()
AP <- c()
PC <- c()
flightEco <- c()
numTaxa <- length(taxa)
allGICs <- array(data = NA,dim=c(length(mvglsData) - 1,4,numSims))
rownames(allGICs) <- names(mvglsData)[1:length(mvglsData) - 1]
colnames(allGICs) <- c("BM","EB","OU", "lambda")
nperm <- 1000

numSims = 100

# run each mvgls model
for (i in 1:(length(mvglsData) - 1)){
  
  set.seed(42)
  
  # get model
  model <- as.formula(paste("Y ~", names(mvglsData[i])))
  
  models <- c(0,0,0,0)
  names(models) <- c("BM","EB","OU","lambda")
  
  start <- as.numeric(format(Sys.time(), "%s"))
  
  for (l in 1:numSims){
    
    temp_tree <- Extant.phy[[l]]
  
    # run different models and select best
    fit_BM <- mvgls(model,
                    data = mvglsData,
                    tree = temp_tree, # get subtree
                    REML = TRUE,
                    model = 'BM',
                    method = 'PL-LOOCV',
                    penalty = 'RidgeArch',
                    error = FALSE)
  
    fit_EB <- mvgls(model,
                    data = mvglsData,
                    tree = temp_tree, # get subtree
                    REML = TRUE,
                    model = 'EB',
                    method = 'PL-LOOCV',
                    penalty = 'RidgeArch',
                    error = FALSE)
  
    fit_OU <- mvgls(model,
                    data = mvglsData,
                    tree = temp_tree, # get subtree
                    REML = TRUE,
                    model = 'OU',
                    method = 'PL-LOOCV',
                    penalty = 'RidgeArch',
                    error = FALSE)
    
    fit_LA <- mvgls(model,
                    data = mvglsData,
                    tree = temp_tree, # get subtree
                    REML = TRUE,
                    model = 'lambda',
                    method = 'PL-LOOCV',
                    penalty = 'RidgeArch',
                    error = FALSE)
    
    # get best model fit
    fits <- list(fit_BM,fit_EB,fit_OU,fit_LA)
    suppressWarnings(
      GICs <- list(GIC(fit_BM),GIC(fit_EB),GIC(fit_OU),GIC(fit_LA)),
      )
    minGIC <- which.min(as.numeric(do.call(cbind.data.frame, lapply(GICs,'[[',2)))) # get index of best model (smallest GIC)
    allGICs[i,,l] <- as.numeric(do.call(cbind.data.frame, lapply(GICs,'[[',2)))
  
    # append fitted model
    bestFit <- fits[[minGIC]]
    
    # increase counter for the best model
    models[[minGIC]] <- models[[minGIC]]+1
    
    mvGLS <- manova.gls(bestFit, test="Pillai", type="II", nperm = nperm, verbose=F) # this will take several minutes, go make yourself a coffee :)
    mvEff <- effectsize(mvGLS)
    
    if (class(mvglsData[[i]]) == "factor"){
      
      # run discriminant analysis
      da <- mvgls.dfa(bestFit, type="II")
      
      # get posteriors
      pred <- predict(da)
      posteriors <- as.matrix(pred$posterior[,2])
      colnames(posteriors) <- names(mvglsData[i])
      PP <- cbind(PP,posteriors)
      
      # get ground truth
      Act <- as.matrix(as.numeric(mvglsData[[i]]) - 1)
      colnames(Act) <- names(mvglsData[i])
      rownames(Act) <- taxa
      flightEco <- cbind(flightEco,Act)
      
      # get misclassification
      misclassification <- matrix(,0,2)
      for (j in 1:length(taxa)){
        if (mvglsData[[i]][j] != pred$class[j]){ # check for disagreement between predicted and known locomotion
          predictedVactual <- t(as.matrix(c(as.numeric(pred$class[j]),as.numeric(mvglsData[[i]][j]))))
          rownames(predictedVactual) <- names(mvglsData[[i]][j])
          colnames(predictedVactual) <- c("predicted","actual")
          misclassification <- rbind(misclassification,predictedVactual)
        }
      }
  
      errorRate <- nrow(misclassification)/length(taxa)
      confidence <- 1-((11-sum((posteriors > 0.66) == (Act == 1) & (posteriors < 0.33) == (Act == 0)))/length(taxa))
      
      # run permutation test of predictions
      
      grp = mvglsData[[i]]
      
      post_obs <- pred$posterior
      post_true <- ifelse(grp == 0,
                          post_obs[,1],
                          post_obs[,2])
      S_obs <- mean(post_true)
      S_perm <- numeric(nperm)
      
      for (k in 1:nperm) {
        
        # permute group labels
        grp_perm <- sample(grp)
        names(grp_perm) <- names(grp)
        
        # refit mvGLS with permuted labels
        mod_i <- mvgls(Y ~ grp_perm,
                       data = list(Y = as.matrix(shoulder_PCA$x), grp_perm = grp_perm),
                       tree = temp_tree,
                       model= bestFit$model,
                       method = 'PL-LOOCV',
                       penalty = 'RidgeArch',
                       error = FALSE)
        
        # refit DFA and get posteriors
        dfa_i <- mvgls.dfa(mod_i)
        pred_i <- predict(dfa_i)
        post_i <- pred_i$posterior
        
        post_perm_true <- ifelse(grp_perm == 0,
                                 post_i[,1],
                                 post_i[,2])
        
        S_perm[k] <- mean(post_perm_true)
        
      }
      
      p_perm <- mean(S_perm >= S_obs)

      mvMANOVA[[names(mvglsData[i])]][[l]] <- list(Formula = model,
                                                   Fit = bestFit,
                                                   Model = bestFit$model,
                                                   MANOVA = mvGLS,
                                                   pMANOVA = mvGLS$pvalue,
                                                   EffectSize = mvEff,
                                                   ER = errorRate,
                                                   conf = confidence,
                                                   pPerm = p_perm)
    }
    else
    {
      mvMANOVA[[names(mvglsData[i])]][[l]] <- list(Formula = model,
                                                   Fit = bestFit,
                                                   Model = bestFit$model,
                                                   MANOVA = mvGLS,
                                                   pMANOVA = mvGLS$pvalue,
                                                   EffectSize = mvEff)
    }
    
    mid <- as.numeric(format(Sys.time(), "%s"))
    percent <- l/numSims
    ETA <- ((1 - percent) * (mid-start) / percent)
    if (l != numSims){
      cat(paste0("\rRunning model: ",paste("Y ~", names(mvglsData[i]))," for tree ", as.character(l), " of ", as.character(numSims),". Estimated completion in: ",ETA %/% 60," min ",floor(ETA %% 60)," seconds "))
    }else{
      cat(paste0("\rRunning model: ",paste("Y ~", names(mvglsData[i]))," for tree ", as.character(l), " of ", as.character(numSims),". Calculations completed in: ",(mid-start) %/% 60," min ",floor((mid-start) %% 60)," seconds "))
    }
  }
  # get proportion of models
  models_prop <- models/numSims
  
  if (class(mvglsData[[i]]) == "factor"){
  
    meanStats <- apply(t(sapply(mvMANOVA[[i]], function(item) {
      c(
        mvStat  = as.numeric(item$MANOVA$stat),
        mvEff   = as.numeric(item$EffectSize$effect),
        mvP     = as.numeric(item$MANOVA$pvalue),
        ER      = as.numeric(item$ER),
        conf    = as.numeric(item$conf),
        pPerm   = as.numeric(item$pPerm)
        )
      })), 2, mean)
    sdStats <- apply(t(sapply(mvMANOVA[[i]], function(item) {
      c(
        mvStat  = as.numeric(item$MANOVA$stat),
        mvEff   = as.numeric(item$EffectSize$effect),
        mvP     = as.numeric(item$MANOVA$pvalue),
        ER      = as.numeric(item$ER),
        conf    = as.numeric(item$conf),
        pPerm   = as.numeric(item$pPerm)
      )
    })), 2, sd)
    sig <- apply(t(sapply(mvMANOVA[[i]], function(item) {
      c(
        mvSig     = as.numeric(item$pMANOVA),
        permSig   = as.numeric(item$pPerm)
      )})<0.05),2,sum)/numSims
    
    cat(paste("\nmvgls model:",paste("Y ~", names(mvglsData[i])),
             "\n  model =", paste0("BM: ",models_prop[1],", EB: ",models_prop[2],", OU: ",models_prop[3],", lambda: ",models_prop[4]),
             "\n  V =    ", paste(sprintf("%.3f",meanStats["mvStat"]),"±",sprintf("%.3f",sdStats["mvStat"])),
             "\n  ξ^2 =  ", paste(sprintf("%.3f",meanStats["mvEff"]),"±",sprintf("%.3f",sdStats["mvEff"])),
             "\n  p =    ", paste(sprintf("%.3f",meanStats["mvP"]),"±",sprintf("%.3f",sdStats["mvP"])),
             "\n  nSig = ", sprintf("%.3f",sig["mvSig"]),
             "\n  err =  ", paste(sprintf("%.3f",meanStats["ER"]),"±",sprintf("%.3f",sdStats["ER"])),
             "\n  conf = ", paste(sprintf("%.3f",meanStats["conf"]),"±",sprintf("%.3f",sdStats["conf"])),
             "\n  p =    ",paste(sprintf("%.3f",meanStats["pPerm"]),"±",sprintf("%.3f",sdStats["pPerm"])),
             "\n  nSig = ", sprintf("%.3f",sig["permSig"]),
       "\n"))
  }
  else
  {
    meanStats <- apply(t(sapply(mvMANOVA[[i]], function(item) {
      c(
        mvStat  = as.numeric(item$MANOVA$stat),
        mvEff   = as.numeric(item$EffectSize$effect),
        mvP     = as.numeric(item$MANOVA$pvalue)
        )
      })), 2, mean)
    sdStats <- apply(t(sapply(mvMANOVA[[i]], function(item) {
      c(
        mvStat  = as.numeric(item$MANOVA$stat),
        mvEff   = as.numeric(item$EffectSize$effect),
        mvP     = as.numeric(item$MANOVA$pvalue)
      )
    })), 2, sd)
    sig <- sum(sapply(mvMANOVA[[i]], function(item) {
      c(
        mvSig     = as.numeric(item$MANOVA$pvalue)
      )})<0.05)/numSims
    cat(paste("\nmvgls model:",paste("Y ~", names(mvglsData[i])),
             "\n  model =", paste0("BM: ",models_prop[1],", EB: ",models_prop[2],", OU: ",models_prop[3],", lambda: ",models_prop[4]),
             "\n  V =    ", paste(sprintf("%.3f",meanStats["mvStat"]),"±",sprintf("%.3f",sdStats["mvStat"])),
             "\n  ξ^2 =  ", paste(sprintf("%.3f",meanStats["mvEff"]),"±",sprintf("%.3f",sdStats["mvEff"])),
             "\n  p =    ", paste(sprintf("%.3f",meanStats["mvP"]),"±",sprintf("%.3f",sdStats["mvP"])),
             "\n  nSig = ", sprintf("%.3f",sig),
       "\n"))
  }
}

# extract GIC statistics
dGICs <- aperm(sweep(aperm(allGICs,c(1,3,2)), c(1,2), apply(allGICs, c(1,3), min), "-"),c(1,3,2))
qGICS <- round(apply(dGICs, c(1,2), quantile, probs = c(0.025, 0.975),na.rm = TRUE),digits=3)
mGICs <- round(apply(allGICs, c(1,2), mean),digits=3)
sGICs <- round(apply(allGICs, c(1,2), sd),digits=3)

rows <- prod(dim(mGICs))
mGICsVec <- array(t(mGICs),dim=c(prod(dim(mGICs)),1))
sGICsVec <- array(t(sGICs),dim=c(prod(dim(mGICs)),1))

for (i in 1:prod(dim(mGICs))){
  cat(paste(sprintf("%.3f",mGICsVec[i]),"±",sprintf("%.3f",sGICsVec[i])),"\n")
}

q05 <- array(t(qGICS[1,,]),dim=c(prod(dim(qGICS)[c(2,3)]),1))
q95 <- array(t(qGICS[2,,]),dim=c(prod(dim(qGICS)[c(2,3)]),1))
for (i in 1:prod(dim(qGICS)[c(2,3)])){
  cat(paste(sprintf("%.3f",q05[i]),"-",sprintf("%.3f",q95[i])),"\n")
}

for (i in 1:length(mvMANOVA)){
  if (class(mvglsData[[i]]) == "factor"){
    
    meanStats <- apply(t(sapply(mvMANOVA[[i]], function(item) {
      c(
        mvStat  = as.numeric(item$MANOVA$stat),
        mvEff   = as.numeric(item$EffectSize$effect),
        mvP     = as.numeric(item$MANOVA$pvalue),
        ER      = as.numeric(item$ER),
        conf    = as.numeric(item$conf),
        pPerm   = as.numeric(item$pPerm)
      )
    })), 2, mean)
    sdStats <- apply(t(sapply(mvMANOVA[[i]], function(item) {
      c(
        mvStat  = as.numeric(item$MANOVA$stat),
        mvEff   = as.numeric(item$EffectSize$effect),
        mvP     = as.numeric(item$MANOVA$pvalue),
        ER      = as.numeric(item$ER),
        conf    = as.numeric(item$conf),
        pPerm   = as.numeric(item$pPerm)
      )
    })), 2, sd)
    sig <- apply(t(sapply(mvMANOVA[[i]], function(item) {
      c(
        mvSig     = as.numeric(item$pMANOVA),
        permSig   = as.numeric(item$pPerm)
      )})<0.05),2,sum)/numSims
    
    cat(paste("\nmvgls model:",paste("Y ~", names(mvglsData[i])),
              "\n  model =", paste0("BM: ",models_prop[1],", EB: ",models_prop[2],", OU: ",models_prop[3],", lambda: ",models_prop[4]),
              "\n  V =    ", paste(sprintf("%.3f",meanStats["mvStat"]),"±",sprintf("%.3f",sdStats["mvStat"])),
              "\n  ξ^2 =  ", paste(sprintf("%.3f",meanStats["mvEff"]),"±",sprintf("%.3f",sdStats["mvEff"])),
              "\n  p =    ", paste(sprintf("%.3f",meanStats["mvP"]),"±",sprintf("%.3f",sdStats["mvP"])),
              "\n  nSig = ", sprintf("%.3f",sig["mvSig"]),
              "\n  err =  ", paste(sprintf("%.3f",meanStats["ER"]),"±",sprintf("%.3f",sdStats["ER"])),
              "\n  conf = ", paste(sprintf("%.3f",meanStats["conf"]),"±",sprintf("%.3f",sdStats["conf"])),
              "\n  p =    ",paste(sprintf("%.3f",meanStats["pPerm"]),"±",sprintf("%.3f",sdStats["pPerm"])),
              "\n  nSig = ", sprintf("%.3f",sig["permSig"]),
              "\n"))
  }
  else
  {
    meanStats <- apply(t(sapply(mvMANOVA[[i]], function(item) {
      c(
        mvStat  = as.numeric(item$MANOVA$stat),
        mvEff   = as.numeric(item$EffectSize$effect),
        mvP     = as.numeric(item$MANOVA$pvalue)
      )
    })), 2, mean)
    sdStats <- apply(t(sapply(mvMANOVA[[i]], function(item) {
      c(
        mvStat  = as.numeric(item$MANOVA$stat),
        mvEff   = as.numeric(item$EffectSize$effect),
        mvP     = as.numeric(item$MANOVA$pvalue)
      )
    })), 2, sd)
    sig <- sum(sapply(mvMANOVA[[i]], function(item) {
      c(
        mvSig     = as.numeric(item$MANOVA$pvalue)
      )})<0.05)/numSims
    cat(paste("\nmvgls model:",paste("Y ~", names(mvglsData[i])),
              "\n  model =", paste0("BM: ",models_prop[1],", EB: ",models_prop[2],", OU: ",models_prop[3],", lambda: ",models_prop[4]),
              "\n  V =    ", paste(sprintf("%.3f",meanStats["mvStat"]),"±",sprintf("%.3f",sdStats["mvStat"])),
              "\n  ξ^2 =  ", paste(sprintf("%.3f",meanStats["mvEff"]),"±",sprintf("%.3f",sdStats["mvEff"])),
              "\n  p =    ", paste(sprintf("%.3f",meanStats["mvP"]),"±",sprintf("%.3f",sdStats["mvP"])),
              "\n  nSig = ", sprintf("%.3f",sig),
              "\n"))
  }
}

# plot EcoPhyloMobilitySpaces
ecoData <- traits[,c(10:ncol(traits))]
ecoData <- abind(1-ecoData,ecoData,along=3)
dimnames(ecoData)[[3]] <- c('absent','present')
dimnames(ecoData)[[2]] <- colnames(traits[,c(10:ncol(traits))])

catColours <- rev(viridis(ncol(ecoData)))

# plot sfPCA with predicted ecology (EcoPhyloMobilitySpace)
for (i in 1:ncol(ecoData)){
  tips <- ecoData[c(1:length(taxa)),i,]
  cols <- c("#bababa",catColours[i])
  
  # plot PC1 vs PC2
  phylomorphospace(Extant_mean.phy, 
                   shoulder_PCA$x[,c(1,2)],
                   shoulder_PCA$anc_mean[,c(1,2)], # get mean phylo
                   label="off",
                   xlab = paste("sfPC 1: ",round(shoulder_PCA$s[1]*100,2),"%", sep=""),
                   ylab = paste("sfPC 2: ",round(shoulder_PCA$s[2]*100,2),"%", sep=""),
                   node.size = NA,
                   xlim = c(floor(min(shoulder_PCA$x[,1])),ceiling(max(shoulder_PCA$x[,1]))),
                   ylim = c(floor(min(shoulder_PCA$x[,2])),ceiling(max(shoulder_PCA$x[,2]))),
                   axes=FALSE)
  axis(1, at=seq(-10, 5, by = 5))
  axis(2, at=seq(-4, 2, by = 2))
  abline(h=0, col="gray")
  abline(v=0, col="gray")
  
  # plot convex hulls for each taxon
  for (j in 1:2){
    grp <- ecoData[,i,j] > 0.666
    convexHull <- chull(shoulder_PCA$x[grp,c(1,2)])
    polygon(x = shoulder_PCA$x[grp,1][convexHull], y = shoulder_PCA$x[grp,2][convexHull],col = paste(substring(cols[j], 1, 7), "55",sep=""),border = NA)
  }
  
  # plot tips
  for(j in 1:nrow(tips)){
    if (tips[j,1] == 0){
      points(shoulder_PCA$x[j,c(1,2)], bg = cols[2],pch = 21, cex = 2.5)
    }
    else if(tips[j,1] == 1){
      points(shoulder_PCA$x[j,c(1,2)], bg = cols[1], pch = 21, cex = 2.5)
    }
  }
  
  title(colnames(ecoData)[i])
  
  # plot PC1 vs PC3
  phylomorphospace(Extant_mean.phy, 
                   shoulder_PCA$x[,c(1,3)],
                   shoulder_PCA$anc_mean[,c(1,3)],
                   label="off",
                   xlab = paste("fPC 1: ",round(shoulder_PCA$s[1]*100,2),"%", sep=""),
                   ylab = paste("fPC 3: ",round(shoulder_PCA$s[3]*100,2),"%", sep=""),
                   node.size = NA,
                   xlim = c(floor(min(shoulder_PCA$x[,1])),ceiling(max(shoulder_PCA$x[,1]))),
                   ylim = c(floor(min(shoulder_PCA$x[,3])),ceiling(max(shoulder_PCA$x[,3]))),
                   axes=FALSE)
  axis(1, at=seq(-10, 5, by = 5))
  axis(2, at=seq(-2, 4, by = 2))
  abline(h=0, col="gray")
  abline(v=0, col="gray")
  
  # plot convex hulls for each taxon
  for (j in 1:2){
    grp <- ecoData[,i,j] > 0.666
    convexHull <- chull(shoulder_PCA$x[grp,c(1,3)])
    polygon(x = shoulder_PCA$x[grp,1][convexHull], y = shoulder_PCA$x[grp,3][convexHull],col = paste(substring(cols[j], 1, 7), "55",sep=""),border = NA)
  }
  
  # plot tips
  for(j in 1:nrow(tips)){
    if (tips[j,1] == 0){
      points(shoulder_PCA$x[j,c(1,3)], bg = cols[2],pch = 21, cex = 2.5)
    }
    else if(tips[j,1] == 1){
      points(shoulder_PCA$x[j,c(1,3)], bg = cols[1], pch = 21, cex = 2.5)
    }
  }
  
  title(colnames(ecoData)[i])
}

