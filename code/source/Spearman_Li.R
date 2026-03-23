coeQTL_li_test<-function(X, Geno, Bar){
  # Subset for the two genes
  n_cell = nrow(Bar) # total number of cells
  n_gene = ncol(X)
  n_ind = length(unique(Bar[,1]))
  # match Geno with Bar$ind_ID
  ind_match <- match(unique(Bar$ind_ID), rownames(Geno))
  Geno <- Geno[ind_match, ]
  # group X from the same individual together and reorder seq_depth
  cell_match <- match(Bar$cell_ID, rownames(X))
  X <- X[cell_match, ]
  
  # get a matching list of indexes and order it by indexes
  ind_cell<- split(seq_along(cell_match), Bar$ind_ID)
  ind_cell <- ind_cell[order(sapply(ind_cell, min))]
  n_ind_cell <- sapply(ind_cell, length)
  
  # dimension check
  if(!identical(rownames(X), Bar$cell_ID)){
    X <- X[rownames(X) %in% Bar$cell_ID, , drop = FALSE]
    Bar <- Bar[Bar$cell_ID %in% rownames(X), , drop = FALSE]
  } # match the cells in barcode and X if they are not matched
  if(length(unique(Bar$ind_ID))!=length(Geno)){
    stop('# of subject of genotype need to numch # of subject in scRNA-seq.')
  }
  # co-eQTL filtering
  z_stat<-c()
  for (i in 1:n_ind){
    spearman_corr <- cor(X[ind_cell[[i]],1], X[ind_cell[[i]],2], method = "spearman")
    t<-spearman_corr * sqrt((n_ind_cell[i] - 2) / (1 - spearman_corr^2))
    z<-qnorm(pt(abs(t), df = (n_ind_cell[i] - 2), lower.tail = FALSE)) * sign(-t)
    z_stat<-c(z_stat, z)
  }
  
  alpha<-0.05
  sig_prop<-sum(abs(z_stat) > qnorm(1-(alpha/2)), na.rm = T)/ length(z_stat)
  
  # Remove NA values from z_stat and corresponding values in Geno
  valid_idx <- !is.na(z_stat)  # Identify non-NA indices
  
  # Compute Spearman correlation on filtered values
  cor_QTL <- cor(z_stat[valid_idx], Geno[valid_idx], method = "spearman")
  t_QTL<-cor_QTL * sqrt((sum(valid_idx) - 2) / (1 - cor_QTL^2))
  z_QTL<-qnorm(pt(abs(t_QTL), df = (sum(valid_idx) - 2), lower.tail = FALSE)) * sign(-t_QTL)
  
  result <- data.frame(
    Corr = cor_QTL,
    z_stat = z_QTL,
    sig_prop = sig_prop,
    sprase = sum(valid_idx)!=n_ind
  )
  return(result)
}