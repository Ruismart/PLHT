#' @title Using PLHT to measure the postnatal development level -- plht.seur(input seurat.object)
#'
#' @description Please check https://github.com/Ruismart/PLHT for details of the method and code example to plot the result;
#'
#' @param seur.obj A well-normalized seurat object containing at least two conditions
#'                     which are associated with postnatal development
#'
#' @param assay To select assays-'RNA/SCT'-scale.data for calculation, default is "RNA"
#'
#' @param condition The condition column in seur.obj@meta.data
#'
#' @param stsp To specify standard sample condition in seur.obj@meta.data$condition,
#'                 the final trajectory.score would set 0 for the median(/mean) of this condition.
#' @param stsp.type Set "median"(default) or "mean" value for stsp
#'
#' @param mat.coef.EpC Coefficient Matrix for PCs(principal components) of Epithelium, built-in data
#' @param mat.coef.Fib Coefficient Matrix for PCs(principal components) of Fibroblast, built-in data
#'
#' @param features.overlap TRUE/FALSE: TRUE(default) to include overlapped features of EpC/Fib in the calculation.
#'
#' @return Same seurat object with Tc.EpC/Tc.Fib added as new columns in meta.data
#'
#' @export
#'
#' @examples #
#'
plht.seur <- function(seur.obj,
                      assay="RNA",
                      condition="condition",
                      stsp="CTL|WT|D0|P0",
                      stsp.type="median",
                      mat.coef.EpC = mat.coef.EpC,
                      mat.coef.Fib = mat.coef.Fib,
                      features.overlap = TRUE){

  # for seurat obj, directly using scale.data instead of re-scaling
  #   then the data need to be well normalized at first
  test.z <- as.matrix(seur.obj@assays[[assay]]@scale.data)

  ### two core steps
  ##
  ### Calculation 1:  Matrix Multiplication for custom PCs
  ##   new PC results =  t(scale.data) %*% mat.coef
  ##
  ### Calculation 2:  Weighted Linear Transformation
  ##   formula.EpC:   Tc = -1.31*(Y-Y0) + 2.36*(Z-Z0)    (Y: EpC.PC3; Z: EpC.PC5)
  ##   formula.Fib:   Tc = 1.1389*(U-U0) + 0.7681*(V-V0)    (U: Fib.PC1; V: Fib.PC2)
  ###

  feature1.tmp <- intersect(rownames(test.z), rownames(mat.coef.EpC))
  feature2.tmp <- intersect(rownames(test.z), rownames(mat.coef.Fib))

  overlap.raw <- intersect(rownames(mat.coef.EpC), rownames(mat.coef.Fib))
  overlap.tmp <- intersect(feature1.tmp, feature2.tmp)

  if(features.overlap==TRUE){
    feature1 <- feature1.tmp
    feature2 <- feature2.tmp
  }else{
    feature1 <- setdiff(feature1.tmp, overlap.raw)
    feature2 <- setdiff(feature2.tmp, overlap.raw)
  }

  overlap.new <- intersect(feature1, feature2)

  ## Calculation 1
  #
  PC.EpC <- t(test.z[feature1,]) %*% mat.coef.EpC[feature1,]
  PC.Fib <- t(test.z[feature2,]) %*% mat.coef.Fib[feature2,]

  names.stsp <- rownames(seur.obj@meta.data)[grep(stsp,seur.obj@meta.data[,condition])]

  ## Calculation 2
  # Tc.EpC
  Y0 <- get(stsp.type)(PC.EpC[names.stsp,"PC_3"])
  Z0 <- get(stsp.type)(PC.EpC[names.stsp,"PC_5"])

  Tc.EpC <- -1.31*(PC.EpC[,"PC_3"]-Y0) + 2.36*(PC.EpC[,"PC_5"]-Z0)

  # Tc.Fib
  U0 <- get(stsp.type)(PC.Fib[names.stsp,"PC_1"])
  V0 <- get(stsp.type)(PC.Fib[names.stsp,"PC_2"])

  Tc.Fib <- 1.1389*(PC.Fib[,"PC_1"]-U0) + 0.7681*(PC.Fib[,"PC_2"]-V0)

  #
  seur.obj$Tc.EpC <- Tc.EpC
  seur.obj$Tc.Fib <- Tc.Fib


  ## output
  # other sample/calculation info (this could expand if needed)
  cat(paste0("plht: \nEpC features  ",dim(mat.coef.EpC)[1],"\nexpressed  ",length(feature1),
             "\nFib features  ",dim(mat.coef.Fib)[1],"\nexpressed  ",length(feature2),

             "\n\noverlapped features  ",length(overlap.raw),
             "\nexpressed  ",length(overlap.tmp),
             "\nused  ",length(overlap.new)))

  # return seurat object with Tc.EpC/Tc.Fib added as new columns in meta.data
  return(seur.obj)

}




