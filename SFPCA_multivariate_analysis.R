## ==== set directory and clear environment ==== ##

setwd("/Users/itz/Documents/Cambridge/PhD/Data_Chapter_03/Data/R")
rm(list=ls())	# clear memory
oldPar <- par(no.readonly = TRUE) # clean par to reset plotting


## ==== load the required packages ==== ##

require( geomorph )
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


## ==== load tree ==== ##

Extant.phy <- read.tree("data_tree.tre") # load in Stiller et al. 2024 tree
Extant.phy$root.time <- max(nodeHeights(Extant.phy))

## ==== load SFPCA data ==== ##

PCA_table <- read.csv("Shoulder_PC_scores_2.csv", header = T)
rowNames <- PCA_table$Row
PCA_table <- as.data.frame(PCA_table[,c(2:11)])
rownames(PCA_table) <- rowNames
specimens <- rownames(PCA_table)[c(1:11)]
extantTaxa <- c("Eudromia_elegans", "Alectoris_rufa", "Oxyura_vittata", "Columba_oenas",
                "Haematopus_ostralegus", "Xema_sabini",  "Puffinus_puffinus", "Pelecanoides_urinatrix",
                "Accipiter_nisus","Strix_aluco","Pica_pica")

scores <- PCA_table[c(1:11),]
rownames(scores) <- extantTaxa
scores <- scores[Extant.phy$tip.label,]


## ==== run mvgls to get ancestral scores ==== ##

# fit data to phylogeny based on best supported model
ancFitLA <- mvgls(as.matrix(scores) ~ 1,
                  tree = Extant.phy, # get subtree
                  REML = TRUE,
                  model = 'lambda',
                  method = 'PL-LOOCV',
                  penalty = 'RidgeArch',
                  error = FALSE)
ancFitBM <- mvgls(as.matrix(scores) ~ 1,
                  tree = Extant.phy, # get subtree
                  REML = TRUE,
                  model = 'BM',
                  method = 'PL-LOOCV',
                  penalty = 'RidgeArch',
                  error = FALSE)
ancFitEB <- mvgls(as.matrix(scores) ~ 1,
                  tree = Extant.phy, # get subtree
                  REML = TRUE,
                  model = 'EB',
                  method = 'PL-LOOCV',
                  penalty = 'RidgeArch',
                  error = FALSE)
ancFitOU <- mvgls(as.matrix(scores) ~ 1,
                  tree = Extant.phy, # get subtree
                  REML = TRUE,
                  model = 'OU',
                  method = 'PL-LOOCV',
                  penalty = 'RidgeArch',
                  error = FALSE)


# get best model fit
fits <- list(ancFitLA,ancFitBM,ancFitEB,ancFitOU)
suppressWarnings(
  GICs <- list(GIC(ancFitLA),GIC(ancFitBM), GIC(ancFitEB),GIC(ancFitOU))
)
minGIC <- which.min(as.numeric(do.call(cbind.data.frame, lapply(GICs,'[[',2)))) # get index of best model (smallest GIC)

# estimate ancestral scores
anc_scores <- ancestral(fits[[minGIC]])
rownames(anc_scores) <- c(12:21)

shoulder_PCA <- list(x = scores,
                     d = PCA_table[12,],
                     s = PCA_table[13,],
                     anc = anc_scores)

# plot sfPCA
PCA_colours <- c('#5fbfa2',
                 '#0a815f',
                 '#18674d',
                 '#3a6b73',
                 '#1f7a8b',
                 '#6a8497',
                 '#88a6bf',
                 '#cbb168',
                 '#f39423',
                 '#d76634',
                 '#8c1b22')

# plot PC1 vs PC2
phylomorphospace(Extant.phy, 
                 shoulder_PCA$x[,c(1,2)],
                 shoulder_PCA$anc[,c(1,2)],
                 label="off",
                 xlab = paste("sfPC 1: ",round(shoulder_PCA$s[1]*100,2),"%", sep=""),
                 ylab = paste("sfPC 2: ",round(shoulder_PCA$s[2]*100,2),"%", sep=""),
                 node.size=c(0.75,0.75),
                 xlim = c(min(shoulder_PCA$x[,1]),max(shoulder_PCA$x[,1])),
                 ylim = c(min(shoulder_PCA$x[,2]),max(shoulder_PCA$x[,2])),
                 anc = shoulder_PCA$anc)
abline(h=0, col="gray")
abline(v=0, col="gray")
points(shoulder_PCA$x[,c(1,2)],col = PCA_colours, pch = 19, cex = 1)

# plot PC1 vs PC3
phylomorphospace(Extant.phy, 
                 shoulder_PCA$x[,c(1,3)],
                 shoulder_PCA$anc[,c(1,3)],
                 label="off",
                 xlab = paste("sfPC 1: ",round(shoulder_PCA$s[1]*100,2),"%", sep=""),
                 ylab = paste("sfPC 3: ",round(shoulder_PCA$s[3]*100,2),"%", sep=""),
                 node.size=c(0.75,0.75),
                 xlim = c(min(shoulder_PCA$x[,1]),max(shoulder_PCA$x[,1])),
                 ylim = c(min(shoulder_PCA$x[,3]),max(shoulder_PCA$x[,3])))
abline(h=0, col="gray")
abline(v=0, col="gray")
points(shoulder_PCA$x[,c(1,3)],col = PCA_colours, pch = 19, cex = 1)

# plot spherical distance matrix
Phy.dendro <- as.dendrogram.phylo(Extant.phy)
PCA.dist <- dist(shoulder_PCA$x[,1:dim(shoulder_PCA$x)[2]])
dist.mat <- as.matrix(PCA.dist)
dist.mat <- t(dist.mat[order(match(rownames(dist.mat), Extant.phy$tip.label)),])
dist.mat <- dist.mat[order(match(rownames(dist.mat), Extant.phy$tip.label)),]

heatmap(as.matrix(dist.mat),Rowv = NA, Colv = NA, symm = TRUE,col=rev(colorRampPalette(brewer.pal(9,"RdYlBu"))(40)))

par(mar=c(0.1, 0.1, 0.1, 0.1))
phylo.heatmap(Extant.phy,shoulder_PCA$x[,1:dim(shoulder_PCA$x)[2]],
              standardize=F,fsize=c(0.7,0.7,0.7),
              pts=FALSE,split=c(0.5,0.5),
              colors = rev(colorRampPalette(brewer.pal(9,"YlGnBu"))(40)),
              mar=rep(0.1,4))
par(oldPar)


## ==== check for correlations along sfPC axes ==== ##

# get SFP measures
SFP_data <- read.csv("SFP_measures_2.csv", header = T)
SFProwNames <- SFP_data$Species
SFP_data <- as.data.frame(SFP_data[,c(2:ncol(SFP_data))])
rownames(SFP_data) <- SFProwNames
SFP_data <- SFP_data[Extant.phy$tip.label,]

# plot SFP size measures
par(mfrow=c(3,4))
par(mar=c(2.5,2.5,1.5,0.5))

for (i in 1:3){
  
  # get correlation between sfPC axes and size measures
  plot(SFP_data$V,shoulder_PCA$x[,i],col = PCA_colours, pch = 19, cex = 1)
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

Kobs <- Keigen(PCA_90,Extant.phy,test=F,lambda=ancFitLA$param) # observed data
Kperm <- Keigen(PCA_90,Extant.phy,test=T,GLS.center = F,lambda=ancFitLA$param) # simulated data
Kscores <- array(data = NA, dim = c(5,ncol(PCA_90)))
dimnames(Kscores)[[1]] <- c("Eigenvalue","upper","lower","Z","p")
dimnames(Kscores)[[2]] <- paste(rep("Kcomp",ncol(PCA_90)),as.character(c(1:ncol(PCA_90))),sep='')
Kstats <- array(data=NA,dim=c(3,3))
dimnames(Kstats)[[1]] <- c("KA","KG","Kmult")
dimnames(Kstats)[[2]] <- c("stat","Z","p")

# get K components
K_perm_mean <- apply(Kperm$rand.eigen.values,1,mean)
q <- apply(Kperm$rand.eigen.values, 1, quantile, probs = c(0.025, 0.975))
Kscores[1,] <- Kobs$eig.ob$values # scores
Kscores[2,] <- q[2,] # upper bounds 95 conf. interval
Kscores[3,] <- q[1,] # lower bounds 95 conf. interval
Kscores[4,] <- (Kobs$eig.ob$values - apply(Kperm$rand.eigen.values,1,mean)) / apply(Kperm$rand.eigen.values,1,sd) # Z
Kscores[5,] <- sapply(1:length(Kobs$eig.ob$values), function(i){(sum(Kperm$rand.eigen.values[i, ] >= Kobs$eig.ob$values[i]) + 1) /(ncol(Kperm$rand.eigen.values) + 1)})

# get KA
KA_obs  <- Kobs$traceK / length(Kobs$eig.ob$values)
KA_perm <- Kperm$traceK / length(Kperm$eig.ob$values)
Kstats[1,1] <- KA_obs
Kstats[1,2] <- (KA_obs - mean(KA_perm)) / sd(KA_perm)
Kstats[1,3] <- (sum(KA_perm >= KA_obs) + 1) / (length(KA_perm) + 1)

# get KG
KG_obs  <- Kobs$detK^(1/length(Kobs$eig.ob$values))
KG_perm <- Kperm$detK^(1/length(Kperm$eig.ob$values))
Kstats[2,1] <- KG_obs
Kstats[2,2] <- (KG_obs - mean(KG_perm)) / sd(KG_perm)
Kstats[2,3] <- (sum(KG_perm >= KG_obs) + 1) / (length(KG_perm) + 1)

# get Kmult
Kstats[3,1] <- Kobs$Kmult
Kstats[3,2] <- (Kobs$Kmult - mean(Kperm$Kmult)) / sd(Kperm$Kmult)
Kstats[3,3] <- (sum(Kperm$Kmult >= Kobs$Kmult) + 1)/(length(Kperm$Kmult) + 1)

scores_KA <- as.matrix(PCA_90) %*% Kobs$eig.ob$vectors[,c(1,2)]
var_KA <- diag(var(scores_KA))          # variance along K_A axis
total_var <- sum(shoulder_PCA$d)  # total PCA variance

prop_KA <- var_KA / total_var # get proportion of phylogenetic signal explaining overall variance

# plot K components
phylomorphospace(Extant.phy, 
                 scores_KA,
                 label="off",
                 xlab = paste("K-component 1: ",round(prop_KA[1]*100,2),"%", sep=""),
                 ylab = paste("K-component 2: ",round(prop_KA[2]*100,2),"%", sep=""),
                 node.size=c(0.75,0.75))
abline(h=0, col="gray")
abline(v=0, col="gray")
points(scores_KA[,c(1,2)],col = PCA_colours, pch = 19, cex = 1)

kcorr <- summary(lm(scores_KA[,1]~shoulder_PCA$x[,3]))
plot(scores_KA[,1],shoulder_PCA$x[,3],pch=19,cex=1,col=PCA_colours,xlab = paste("K-component 1: ",round(prop_KA[1]*100,2),"%", sep=""),ylab = paste("sfPC 3: ",round(shoulder_PCA$s[3]*100,2),"%", sep=""))
abline(h=0, col="gray")
abline(v=0, col="gray")
abline(lm(scores_KA[,1]~shoulder_PCA$x[,3]))
legend("bottomleft",c(as.expression(bquote(R^2 ~ '= ' ~ .(round(kcorr$r.squared,digits=3)))), bquote('p =' ~.(round(kcorr$coefficients[2,4],digits=3)))), bty = "n")

# summary statistics for for phylogenetic signal
Kstats <- rbind(Kstats,t(Kscores[c(1,4,5),]))

# plot eigenvalues vs random distributions
plot(Kscores[1,],type="l",ylim=c(min(Kperm$rand.eigen.values),max(Kperm$rand.eigen.values)),ylab = "Eigenvalue",xlab="K-component",xaxt="n")
for (i in 1: ncol(Kperm$rand.eigen.values)){
  lines(Kperm$rand.eigen.values[,i],col = "#5fbfa225")
}
lines(Kscores[1,])
lines(Kscores[2,],lty = "dotted")
lines(Kscores[3,],lty = "dotted")
axis(1, at=seq(1, 4, by = 1))


## ==== run multivariate generalised least squares ==== ##

# load trait data #
traits <- read.csv("Flight_eco.csv", header = T)
traits <- traits[order(match(traits$Binomial_name, Extant.phy$tip.label)),]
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
errorRate2 <- c()
PP <- c()
AP <- c()
PC <- c()
flightEco <- c()
numTaxa <- length(taxa)
allGICs <- array(data = NA,dim=c(length(mvglsData) - 1,4))
rownames(allGICs) <- names(mvglsData)[1:length(mvglsData) - 1]
colnames(allGICs) <- c("BM","EB","OU","lambda")

# run each mvgls model
for (i in 1:(length(mvglsData) - 1)){
  
  set.seed(42)
  
  # get model
  model <- as.formula(paste("Y ~", names(mvglsData[i])))
  
  # run different models and select best
  fit_BM <- mvgls(model,
                  data = mvglsData,
                  tree = Extant.phy, # get subtree
                  REML = TRUE,
                  model = 'BM',
                  method = 'PL-LOOCV',
                  penalty = 'RidgeArch',
                  error = FALSE)
  
  fit_EB <- mvgls(model,
                  data = mvglsData,
                  tree = Extant.phy, # get subtree
                  REML = TRUE,
                  model = 'EB',
                  method = 'PL-LOOCV',
                  penalty = 'RidgeArch',
                  error = FALSE)
  
  fit_OU <- mvgls(model,
                  data = mvglsData,
                  tree = Extant.phy, # get subtree
                  REML = TRUE,
                  model = 'OU',
                  method = 'PL-LOOCV',
                  penalty = 'RidgeArch',
                  error = FALSE)
  
  fit_LA <- mvgls(model,
                  data = mvglsData,
                  tree = Extant.phy, # get subtree
                  REML = TRUE,
                  model = 'lambda',
                  method = 'PL-LOOCV',
                  penalty = 'RidgeArch',
                  error = FALSE)
  
  # get best model fit
  fits <- list(fit_BM,fit_EB,fit_OU,fit_LA)
  suppressWarnings(
    GICs <- list(GIC(fit_BM),GIC(fit_EB),GIC(fit_OU),GIC(fit_LA))
  )
  minGIC <- which.min(as.numeric(do.call(cbind.data.frame, lapply(GICs,'[[',2)))) # get index of best model (smallest GIC)
  allGICs[i,] <- as.numeric(do.call(cbind.data.frame, lapply(GICs,'[[',2)))
  
  # append fitted model
  bestFit <- fits[[minGIC]]
  
  mvGLS <- manova.gls(bestFit, test="Pillai", type="II", nperm = 1000, verbose=F) # this will take several minutes, go make yourself a coffee :)
  mvEff <- effectsize(mvGLS)
  
  if (class(mvglsData[[i]]) == "factor"){
    
    # run discriminant analysis
    da <- mvgls.dfa(bestFit, type="II")
    
    # get posteriors
    pred <- predict(da)
    posteriors <- as.matrix(pred$posterior[,2])
    colnames(posteriors) <- names(mvglsData[i])
    PP <- cbind(PP,posteriors)
    
    # get ancestral posteriors
    anc_pred <- predict(da,newdata = as.matrix(shoulder_PCA$anc)) # hard coded here, can't be part of mvglsData list
    anc_post <- as.matrix(anc_pred$posterior[,2])
    colnames(anc_post) <- names(mvglsData[i])
    AP <- cbind(AP,anc_post)
    
    # get ground truth
    Act <- as.matrix(as.numeric(mvglsData[[i]]) - 1)
    colnames(Act) <- names(mvglsData[i])
    rownames(Act) <- taxa
    flightEco <- cbind(flightEco,Act)
    
    # get predicted classes
    P_class <- array(data = NA,dim=c(numTaxa,1))
    rownames(P_class) <- taxa
    colnames(P_class) <- names(mvglsData[i])
    
    P_class[posteriors > 0.66] <- 'present'
    P_class[posteriors < 0.33] <- 'absent'
    P_class[posteriors < 0.66 & posteriors > 0.33 ] <- 'ambiguous'
    
    PC <- cbind(PC,P_class)
    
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

    mvMANOVA[[names(mvglsData[i])]] <- list(Formula = model,
                                            Fit = bestFit,
                                            Model = bestFit$model,
                                            MANOVA = mvGLS,
                                            pvalue = mvGLS$pvalue,
                                            EffectSize = mvEff,
                                            ER = errorRate,
                                            conf = confidence)
    
    cat(paste("\rmvgls model:",paste("Y ~", names(mvglsData[i])),
              ", model = ", paste(bestFit$model),
              ", V =", paste(sprintf("%.3f",mvGLS$stat)),
              ", ξ^2 =", paste(sprintf("%.3f",mvEff$effect)),
              ", p =", paste(sprintf("%.3f",mvGLS$pvalue)),
              ", err = ", paste(sprintf("%.3f",errorRate)),
              ", conf = ", paste(sprintf("%.3f",confidence))),
        "\n")
  }
  else
  {
    
    mvMANOVA[[names(mvglsData[i])]] <- list(Formula = model,
                                            Fit = bestFit,
                                            Model = bestFit$model,
                                            MANOVA = mvGLS,
                                            pvalue = mvGLS$pvalue,
                                            EffectSize = mvEff)
    
    cat(paste("\rmvgls model:",paste("Y ~", names(mvglsData[i])),
              ", model = ", paste(bestFit$model),
              ", V =", paste(sprintf("%.3f",mvGLS$stat)),
              ", ξ^2 =",paste(sprintf("%.3f",mvEff$effect)),
              ", p =", paste(sprintf("%.3f",mvGLS$pvalue))),
        "\n")
  }
}

# combine data with ancestral states estimates
ecoData <- rbind(flightEco,AP)
ecoData <- abind(1-ecoData,ecoData,along=3)
dimnames(ecoData)[[3]] <- c('absent','present')
dimnames(ecoData)[[2]] <- colnames(traits[,c(10:ncol(traits))])

# get ambiguous data and drop absent modes
ancData <- ecoData[c(1:14,21),,2] # only keep important nodes
ancVec <- as.vector(ancData)
for (i in 1:length(ancVec)){if (ancVec[i] < 0.333){ancVec[i] <- 0} else if(ancVec[i] > 0.666){ancVec[i] <- 1}else{ancVec[i] <- 0.5}}
ancData.clean <- array(ancVec,dim = dim(ancData))
rownames(ancData.clean) <- rownames(ancData)
colnames(ancData.clean) <- colnames(ancData)

ancData.prop <- sweep(ancData.clean,2,((1:ncol(ancData.clean))/10),FUN="*")
rownames(ancData.prop)[12] <- "Neornithes"
rownames(ancData.prop)[13] <- "Neognathae"
rownames(ancData.prop)[14] <- "Neoaves"
rownames(ancData.prop)[15] <- "Galloanserae"
ancData.prop <- ancData.prop[c(12,13,15,14,rev(1:(nrow(ancData.prop)-4))),]

# plot tip and ancestral node locomotory modes
image(t(ancData.prop),col=c("#bababaFF",rev(viridis(2*ncol(ancData.clean)-1))),
      axes = F)
axis(1, at = seq(0, 1, length.out =  ncol(ancData.prop)),
     labels = colnames(ancData.prop),
     las = 2,
     cex.axis = 0.75)
axis(2, at = seq(0, 1, length.out = nrow(ancData.prop)),
     labels = rownames(ancData.prop),
     las = 2,
     cex.axis = 0.75)

# plot ancestral state estimations
catColours <- rev(viridis(ncol(ecoData)))

# plot trees with predicted ecology
for (i in 1:ncol(ecoData)){
  tips <- ecoData[c(1:length(taxa)),i,]
  nodes <- ecoData[c((length(taxa)+1):nrow(ecoData)),i,]
  cols <- c("#bababa",catColours[i])
  plot(Extant.phy, use.edge.length = TRUE, label.offset = 4, cex=0.7)
  tiplabels(pie = tips, piecol = cols,  offset = 0.6, cex = 0.5)
  nodelabels(node = as.numeric(rownames(nodes)), pie = nodes, piecol = cols, cex = 0.7)
  title(colnames(ecoData)[i])
}

# plot sfPCA with predicted ecology (EcoPhyloMobilitySpace)
PCA_scores <- rbind(shoulder_PCA$x,shoulder_PCA$anc)
for (i in 1:ncol(ecoData)){
  tips <- ecoData[c(1:length(taxa)),i,]
  nodes <- ecoData[c((length(taxa)+1):nrow(ecoData)),i,]
  cols <- c("#bababa",catColours[i])
  
  # plot PC1 vs PC2
  phylomorphospace(Extant.phy, 
                   shoulder_PCA$x[,c(1,2)],
                   shoulder_PCA$anc[,c(1,2)],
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
    convexHull <- chull(PCA_scores[grp,c(1,2)])
    polygon(x = PCA_scores[grp,1][convexHull], y = PCA_scores[grp,2][convexHull],col = paste(substring(cols[j], 1, 7), "55",sep=""),border = NA)
  }
  
  # plot tips
  for(j in 1:nrow(tips)){
    if (tips[j,1] == 0){
      points(shoulder_PCA$x[j,c(1,2)], bg = cols[2],pch = 21, cex = 2.5)
    }
    else if(tips[j,1] == 1){
      points(shoulder_PCA$x[j,c(1,2)], bg = cols[1], pch = 21, cex = 2.5)
    }
    else{
      floating.pie(shoulder_PCA$x[j,1], shoulder_PCA$x[j,2], tips[j,], radius = 0.3, col = cols)
    }
  }
  
  # plot nodes
  for(j in 1:nrow(nodes)){
    if (nodes[j,1] == 0){
      points(shoulder_PCA$x[j,c(1,2)], bg = cols[2],pch = 21, cex = 2.5)
    }
    else if(nodes[j,1] == 1){
      points(shoulder_PCA$x[j,c(1,2)], bg = cols[1], pch = 21, cex = 2.5)
    }
    else{
      floating.pie(shoulder_PCA$anc[j,1], shoulder_PCA$anc[j,2], nodes[j,], radius = 0.3, col = cols)
    }
  }
  
  title(colnames(ecoData)[i])
  
  # plot PC1 vs PC3
  phylomorphospace(Extant.phy, 
                   shoulder_PCA$x[,c(1,3)],
                   shoulder_PCA$anc[,c(1,3)],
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
    convexHull <- chull(PCA_scores[grp,c(1,3)])
    polygon(x = PCA_scores[grp,1][convexHull], y = PCA_scores[grp,3][convexHull],col = paste(substring(cols[j], 1, 7), "55",sep=""),border = NA)
  }
  
  # plot tips
  for(j in 1:nrow(tips)){
    if (tips[j,1] == 0){
      points(shoulder_PCA$x[j,c(1,3)], bg = cols[2],pch = 21, cex = 2.5)
    }
    else if(tips[j,1] == 1){
      points(shoulder_PCA$x[j,c(1,3)], bg = cols[1], pch = 21, cex = 2.5)
    }
    else{
      floating.pie(shoulder_PCA$x[j,1], shoulder_PCA$x[j,3], tips[j,], radius = 0.3, col = cols)
    }
  }
  
  # plot nodes
  for(j in 1:nrow(nodes)){
    if (nodes[j,1] == 0){
      points(shoulder_PCA$x[j,c(1,3)], bg = cols[2],pch = 21, cex = 2.5)
    }
    else if(nodes[j,1] == 1){
      points(shoulder_PCA$x[j,c(1,3)], bg = cols[1], pch = 21, cex = 2.5)
    }
    else{
      floating.pie(shoulder_PCA$anc[j,1], shoulder_PCA$anc[j,3], nodes[j,], radius = 0.3, col = cols)
    }
  }
  
  title(colnames(ecoData)[i])
}

