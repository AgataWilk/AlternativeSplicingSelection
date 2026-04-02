library(Biobase)
library(e1071)
library(stringr)
library(dplyr)
library(xgboost)
library(matrixStats)

#' Title TwoStageDedupSelection
#' 
#' This function performs a conditional selection where only the best feature of each feature group (gene) is retained. 
#'
#' @param exprGenes matrix of expression data for genes in log scale. 
#' Columns represent samples and rows represent features
#' @param exprAltSpl matrix of expression data for genes in log scale. 
#' Columns represent samples and rows represent features
#' @param y response variable
#' @param fDGenes dataframe containing information about gene features (feature metadata). Must include the geneCol (gene symbols).
#' @param fDAltSpl dataframe containing information about alternative splicing features (feature metadata). Must include the geneCol (gene symbols)
#'  - gene names/IDs should match between fdGenes and fDAltSpl. 
#' @param geneCol name of the fD column containing the feature grouping - gene symbols (defaults to "Gene.Symbol")
#' @param method_sel1 selection method to be used in first stage. Can be "FC" for fold change, 
#'  or "ttest" for t test.
#' @param method_sel2 selection method to be used in second stage. Can be "FC" for fold change, 
#'   "ttest" for t test, or "wilcox" for U Mann-Whitney test.
#' @param removeDuplicateFeatures boolean. If TRUE, only the best feature of the group will be retained.
#' @param nFeaturessel1 the desired feature number for the "filtering" selection. 
#' In case of single-dataset selection 2*nFeaturessel1 passes filtering, 
#' for two-dataset selection nFeaturessel1 is selected from each dataset
#' @param nFeaturessel2 the desired feature number for the second selection - 
#' can be either a single number or a numeric vector 
#'
#' @return list containing features selected for genes, variants, and a merged feature set

#' 



TwoStageDedupSelection <- function(exprGenes, exprAltSpl, y, fDGenes, fDAltSpl, 
                                   positiveClass = "malignant", 
                                   geneCol = "Gene.Symbol", 
                                   method_sel1 = "FC", method_sel2 = "ttest",
                                   removeDuplicateFeatures = TRUE,
                                   nFeaturessel1 = 100){
  if(length(nFeaturessel1)>1){
    stop("nFeaturessel1 must be a single value" )
  }
  fDMerge <- rbind(fDGenes, fDAltSpl)
  exprMerge <- rbind(exprGenes,exprAltSpl)
  
  if(method_sel1 == "ttest"){
    # genefilter's implementation used for speed. Note: this is the base ttest implementation,
    # not Welch test - equal variances are assumed
    ttest_AltSpl <- genefilter::rowttests(exprAltSpl,
                                          as.factor(y), tstatOnly = T)$statistic
    ranking_AltSpl <- order(abs(ttest_AltSpl),decreasing = T)
    
    ttest_Genes <- genefilter::rowttests(exprGenes,
                                         as.factor(y), tstatOnly = T)$statistic
    ranking_Genes <- order(abs(ttest_Genes),decreasing = T)
    
    sel_Genes <- data.frame(idx = ranking_Genes[1:(2*nFeaturessel1)],
                            tstat = ttest_Genes[ranking_Genes[1:(2*nFeaturessel1)]],
                            gene = fDGenes[ranking_Genes[1:(2*nFeaturessel1)],geneCol])
    sel_AltSpl <- data.frame(idx = ranking_AltSpl[1:(2*nFeaturessel1)],
                             tstat = ttest_AltSpl[ranking_AltSpl[1:(2*nFeaturessel1)]],
                             gene = fDAltSpl[ranking_AltSpl[1:(2*nFeaturessel1)],geneCol])
    sel_Merge <- data.frame(idx = c(ranking_Genes[1:(nFeaturessel1)],(ranking_AltSpl[(1:(nFeaturessel1))]+length(ranking_Genes))),
                            tstat = c(ttest_Genes[ranking_Genes[1:(nFeaturessel1)]],ttest_AltSpl[ranking_AltSpl[1:(nFeaturessel1)]]),
                            gene = fDMerge[c(ranking_Genes[1:(nFeaturessel1)],(ranking_AltSpl[(1:(nFeaturessel1))]+length(ranking_Genes))),
                                           geneCol]) 
    sel_Merge <- sel_Merge[order(abs(sel_Merge$tstat),decreasing = T),]
  }else if(method_sel1 == "FC"){
    # FoldChanges calculated as differences due to log transformation
    FCs_AltSpl <- rowMeans(exprAltSpl[, which(y == positiveClass), drop = FALSE]) - 
      rowMeans(exprAltSpl[, which(y != positiveClass), drop = FALSE])
    ranking_AltSpl <- order(abs(FCs_AltSpl),decreasing = T)
    
    FCs_Genes <- rowMeans(exprGenes[, which(y == positiveClass), drop = FALSE]) - 
      rowMeans(exprGenes[, which(y != positiveClass), drop = FALSE])
    ranking_Genes <- order(abs(FCs_Genes),decreasing = T)
    
    sel_Genes <- data.frame(idx = ranking_Genes[1:(2*nFeaturessel1)],
                            FC = FCs_Genes[ranking_Genes[1:(2*nFeaturessel1)]],
                            gene = fDGenes[ranking_Genes[1:(2*nFeaturessel1)],geneCol])
    sel_AltSpl <- data.frame(idx = ranking_AltSpl[1:(2*nFeaturessel1)],
                             FC = FCs_AltSpl[ranking_AltSpl[1:(2*nFeaturessel1)]],
                             gene = fDAltSpl[ranking_AltSpl[1:(2*nFeaturessel1)],geneCol])
    sel_Merge <- data.frame(idx = c(ranking_Genes[1:nFeaturessel1],(ranking_AltSpl[(1:nFeaturessel1)]+length(ranking_Genes))),
                            FC = c(FCs_Genes[ranking_Genes[1:nFeaturessel1]],FCs_AltSpl[ranking_AltSpl[1:nFeaturessel1]]),
                            gene = fDMerge[c(ranking_Genes[1:nFeaturessel1],(ranking_AltSpl[(1:nFeaturessel1)]+length(ranking_Genes))),
                                           geneCol]) 
    sel_Merge <- sel_Merge[order(abs(sel_Merge$FC),decreasing = T),] 
    
  }else{
    stop("method_sel1 must be one of 'FC', 'ttest'")
  }
  
  if(method_sel2 == "FC"){
    sel_AltSpl$FC <- sapply(sel_AltSpl$idx, function(x){
      mean(exprAltSpl[x, which(y == positiveClass)]) - 
        mean(exprAltSpl[x, which(y != positiveClass)])
    })
    sel_AltSpl <- sel_AltSpl[order(abs(sel_AltSpl$FC),decreasing = T),]
    
    sel_Genes$FC <- sapply(sel_Genes$idx, function(x){
      mean(exprGenes[x,which(y == positiveClass)]) - 
        mean(exprGenes[x,which(y != positiveClass)])
    })
    sel_Genes <- sel_Genes[order(abs(sel_Genes$FC),decreasing = T),]
    
    
    sel_Merge$FC <- sapply(sel_Merge$idx, function(x){
      mean(exprMerge[x,which(y == positiveClass)]) - 
        mean(exprMerge[x,which(y != positiveClass)])
    })
    sel_Merge <- sel_Merge[order(abs(sel_Merge$FC),decreasing = T),]
  }else if(method_sel2 == "ttest"){
    sel_AltSpl$tstat <- sapply(sel_AltSpl$idx, function(x){
      t.test(exprAltSpl[x, which(y == positiveClass)],
             exprAltSpl[x, which(y != positiveClass)])$statistic["t"]
    })
    sel_AltSpl <- sel_AltSpl[order(abs(sel_AltSpl$tstat),decreasing = T),]
    
    sel_Genes$tstat <- sapply(sel_Genes$idx, function(x){
      t.test(exprGenes[x,which(y == positiveClass)],
             exprGenes[x,which(y != positiveClass)])$statistic["t"]
    })
    sel_Genes <- sel_Genes[order(abs(sel_Genes$tstat),decreasing = T),]
    
    
    sel_Merge$tstat <- sapply(sel_Merge$idx, function(x){
      t.test(exprMerge[x,which(y == positiveClass)],
             exprMerge[x,which(y != positiveClass)])$statistic["t"]
    })
    sel_Merge <- sel_Merge[order(abs(sel_Merge$tstat),decreasing = T),]
    
  }else if(method_sel2 == "wilcox"){
    sel_AltSpl$pval <- sapply(sel_AltSpl$idx, function(x){
      wilcox.test(exprAltSpl[x,which(y == positiveClass)],
                  exprAltSpl[x,which(y != positiveClass)])$p.value
    })
    sel_AltSpl <- sel_AltSpl[order(abs(sel_AltSpl$pval),decreasing = F),]
    
    sel_Genes$pval <- sapply(sel_Genes$idx, function(x){
      wilcox.test(exprGenes[x,which(y == positiveClass)],
                  exprGenes[x,which(y != positiveClass)])$p.value
    })
    sel_Genes <- sel_Genes[order(abs(sel_Genes$pval),decreasing = F),]
    
    
    sel_Merge$pval <- sapply(sel_Merge$idx, function(x){
      wilcox.test(exprMerge[x,which(y == positiveClass)],
                  exprMerge[x,which(y != positiveClass)])$p.value
    })
    sel_Merge <- sel_Merge[order(abs(sel_Merge$pval),decreasing = F),]
  }else{
    stop("method_sel2 must be one of 'FC', 'ttest','wilcox'")
  }
  
  if(removeDuplicateFeatures){
    sel_Genes <- sel_Genes[!duplicated(sel_Genes$gene),]
    sel_AltSpl <- sel_AltSpl[!duplicated(sel_AltSpl$gene),]
    sel_Merge <- sel_Merge[!duplicated(sel_Merge$gene),]
  }
  
  return(list(sel_Genes = sel_Genes,
              sel_AltSpl = sel_AltSpl,
              sel_Merge = sel_Merge))
  
} 

AltSplClassification <- function(exprGenes, exprAltSpl, phD, fDGenes, fDAltSpl, subSets,
                                 discrCol = "HP", positiveClass = "malignant", geneCol = "Gene.Symbol",
                                 method_sel1 = "FC", method_sel2 = "ttest",
                                 removeDuplicateFeatures = TRUE, zscore = FALSE,
                                 nFeaturessel1 = 100, nFeaturessel2= 1:30){
  if(length(nFeaturessel1)>1){
    stop("nFeaturessel1 must be a single value" )
  }else{
    fDMerge <- rbind(fDGenes, fDAltSpl)
    exprMerge <- rbind(exprGenes,exprAltSpl)
    if(zscore){
      exprAltSpl <- t(scale(t(exprAltSpl)))
      exprGenes <- t(scale(t(exprGenes)))
      exprMerge <- t(scale(t(exprMerge)))
    }
    
    result_Genes <- data.frame()
    result_AltSpl <- data.frame()
    result_Merge <-  data.frame()
    for(it in 1:length(subSets)){
      print(paste0("Processing iteration ",it))
      train_Genes <- exprAltSpl[, subSets[[it]][["train"]], drop = FALSE]
      test_Genes <- exprAltSpl[, subSets[[it]][["test"]], drop = FALSE]
      
      train_AltSpl <- exprAltSpl[, subSets[[it]][["train"]], drop = FALSE]
      test_AltSpl <- exprAltSpl[, subSets[[it]][["test"]], drop = FALSE]
      
      train_Merge <- exprAltSpl[, subSets[[it]][["train"]], drop = FALSE]
      test_Merge <- exprAltSpl[, subSets[[it]][["test"]], drop = FALSE]
      
      train_y <- phD[subSets[[it]][["train"]],discrCol]
      test_y <- phD[subSets[[it]][["test"]],discrCol]
      
      
      rankings <- TwoStageDedupSelection(
        exprGenes = train_Genes, 
        exprAltSpl = train_AltSpl, 
        y = train_y,
        fDGenes = fDGenes, 
        fDAltSpl = fDAltSpl, 
        positiveClass = positiveClass, 
        geneCol = geneCol, 
        method_sel1 = method_sel1, 
        method_sel2 = method_sel2,
        removeDuplicateFeatures = removeDuplicateFeatures,
        nFeaturessel1 = nFeaturessel1
      )
      sel_Genes <- rankings[["sel_Genes"]]
      sel_AltSpl <- rankings[["sel_AltSpl"]]
      sel_Merge <- rankings[["sel_Merge"]]
      
      for(nF in nFeaturessel2){
        
        #Gene model
        mdl_Genes <- svm(x = t(train_Genes[sel_Genes$idx[1:nF], , drop = FALSE]),
                         y = as.factor(train_y),
                         kernel = "radial", type = "C-classification")
        pred_Genes <- as.character(predict(mdl_Genes,t(exprGenes[test_Genes$idx[1:nF],, drop = FALSE])))
        res_Genes <- data.frame(iteration = it,
                                nFeatures = nF,
                                features = I(list(c(rownames(sel_Genes)[1:nF]))),
                                TP = sum(test_y == positiveClass & pred_Genes == positiveClass),
                                TN = sum(test_y != positiveClass & pred_Genes != positiveClass),
                                FP = sum(test_y != positiveClass & pred_Genes == positiveClass),
                                FN = sum(test_y == positiveClass & pred_Genes != positiveClass)
        )
        res_Genes$accuracy = (res_Genes$TP+res_Genes$TN)/(res_Genes$TP+res_Genes$TN+res_Genes$FP+res_Genes$FN)
        res_Genes$sensitivity = (res_Genes$TP)/(res_Genes$TP+res_Genes$FN)
        res_Genes$specificity = (res_Genes$TN)/(res_Genes$TN+res_Genes$FP)
        res_Genes$PPV = (res_Genes$TP)/(res_Genes$TP+res_Genes$FP)
        res_Genes$NPV = (res_Genes$TN)/(res_Genes$TN+res_Genes$FN)
        
        result_Genes <- rbind(result_Genes,res_Genes)
        
        #AltSpl model
        mdl_AltSpl <- svm(x = t(test_AltSpl[sel_AltSpl$idx[1:nF], , drop = FALSE]),
                          y = as.factor(y_train),
                          kernel = "radial", type = "C-classification")
        pred_AltSpl <- as.character(predict(mdl_AltSpl,t(test_AltSpl[sel_AltSpl$idx[1:nF],, drop = FALSE])))
        res_AltSpl <- data.frame(iteration = it,
                                 nFeatures = nF,
                                 features = I(list(c(rownames(sel_AltSpl)[1:nF]))),
                                 TP = sum(test_y == positiveClass & pred_AltSpl == positiveClass),
                                 TN = sum(test_y != positiveClass & pred_AltSpl != positiveClass),
                                 FP = sum(test_y != positiveClass & pred_AltSpl == positiveClass),
                                 FN = sum(test_y == positiveClass & pred_AltSpl != positiveClass)
        )
        res_AltSpl$accuracy = (res_AltSpl$TP+res_AltSpl$TN)/(res_AltSpl$TP+res_AltSpl$TN+res_AltSpl$FP+res_AltSpl$FN)
        res_AltSpl$sensitivity = (res_AltSpl$TP)/(res_AltSpl$TP+res_AltSpl$FN)
        res_AltSpl$specificity = (res_AltSpl$TN)/(res_AltSpl$TN+res_AltSpl$FP)
        res_AltSpl$PPV = (res_AltSpl$TP)/(res_AltSpl$TP+res_AltSpl$FP)
        res_AltSpl$NPV = (res_AltSpl$TN)/(res_AltSpl$TN+res_AltSpl$FN)
        
        result_AltSpl <- rbind(result_AltSpl,res_AltSpl)
        
        #Merged model
        mdl_Merge <- svm(x = t(train_Merge[sel_Merge$idx[1:nF], , drop = FALSE]),
                         y = as.factor(y_train),
                         kernel = "radial", type = "C-classification")
        pred_Merge <- as.character(predict(mdl_Merge,t(test_Merge[sel_Merge$idx[1:nF],, drop = FALSE])))
        res_Merge <- data.frame(iteration = it,
                                nFeatures = nF,
                                features = I(list(c(rownames(sel_Merge)[1:nF]))),
                                TP = sum(test_y == positiveClass & pred_Merge == positiveClass),
                                TN = sum(test_y != positiveClass & pred_Merge != positiveClass),
                                FP = sum(test_y != positiveClass & pred_Merge == positiveClass),
                                FN = sum(test_y == positiveClass & pred_Merge != positiveClass)
        )
        res_Merge$accuracy = (res_Merge$TP+res_Merge$TN)/(res_Merge$TP+res_Merge$TN+res_Merge$FP+res_Merge$FN)
        res_Merge$sensitivity = (res_Merge$TP)/(res_Merge$TP+res_Merge$FN)
        res_Merge$specificity = (res_Merge$TN)/(res_Merge$TN+res_Merge$FP)
        res_Merge$PPV = (res_Merge$TP)/(res_Merge$TP+res_Merge$FP)
        res_Merge$NPV = (res_Merge$TN)/(res_Merge$TN+res_Merge$FN)
        
        result_Merge <- rbind(result_Merge,res_Merge)
        
        
        
      }
    }  
    return(list(Genes = result_Genes,
                AltSpl = result_AltSpl,
                Merge = result_Merge))
  }
}  
