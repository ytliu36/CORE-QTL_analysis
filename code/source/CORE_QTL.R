eta_sq_wls <- function(e_i, ind_cell, seq_2, seq_4, var1 ,var2, quantile_adj, q1 = NULL, q3 = NULL) {
  eta_num <- 0
  eta_den <- 0
  for (i in seq_along(ind_cell)) {
    e_ic <- e_i[ind_cell[[i]]]
    s_ic2 <- seq_2[ind_cell[[i]]]
    s_ic4 <- seq_4[ind_cell[[i]]]
    varx1 <- var1[ind_cell[[i]]] # weight based on gene1
    varx2 <- var2[ind_cell[[i]]] # weight based on gene2
    varx <- outer(varx1*varx2,varx1*varx2)
    if (quantile_adj){varx<-pmax(pmin(varx, q3), q1)} # option for adjusting for quantiles of weights
    num <- (e_ic * s_ic2) %*% t(e_ic * s_ic2) / varx # numerator for each individual
    den <- s_ic4 %*% t(s_ic4) / varx # denominator for each individual
    eta_num <- eta_num + sum(num) - sum(diag(num))
    eta_den <- eta_den + sum(den) - sum(diag(den))
  }
  return(eta_num / eta_den)
}

eta_sq_wls_new<-function(e_i, ind_cell, seq_2, seq_4, seq_8, var1 ,var2){
  # construct a ind*cell matrix
  G <- matrix(0, nrow = n_ind, ncol = n_cell)
  for (i in 1:n_ind) {
    G[i, ind_cell[[i]]] <- 1
  }
  
  den <- sum( (G %*% (seq_4/var1/var2))^2 -  (G %*% (seq_8/var1^2/var2^2)) )
  num <- sum( (G %*% (e_i * seq_2/var1/var2))^2 -  G %*% (e_i^2 * seq_4/var1^2/var2^2))
  return(num/den)
  
}

tau_sq_wls <- function(e_i, seq_2, seq_3, seq_4, wseq_8, varx_d, sigma, mu2, mu_sigma) {
  e_sig_eta<-(e_i^2-seq_2*sigma-seq_2*mu2-seq_3*mu_sigma)/varx_d
  tau<-sum(e_sig_eta*seq_4)/wseq_8
  return(tau)
}

Beta_update <- function(y_i, m_i, ind_cell, seq_2, seq_3, seq_4, sigma, mu2, mu_sigma, eta, tau) {
  MVM <- 0
  MVy <- 0
  for (i in seq_along(ind_cell)) {
    d_ic <- m_i[ind_cell[[i]][1], ] # only use the covariates of the first cell - can not coomodate cell level covariates
    y_ic <- y_i[ind_cell[[i]]]
    s_ic2 <- seq_2[ind_cell[[i]]]
    s_ic3 <- seq_3[ind_cell[[i]]]
    s_ic4 <- seq_4[ind_cell[[i]]]
    sigma_ij <- sigma[ind_cell[[i]][1]]
    mu2_ij <- mu2[ind_cell[[i]][1]]
    mu_sigma_ij <- mu_sigma[ind_cell[[i]][1]]
    w_i <- 1 / (s_ic2 * sigma_ij + s_ic2 * mu2_ij + s_ic3 * mu_sigma_ij +s_ic4 * tau)
    b_i <- as.vector(eta / (1 + eta * w_i %*% s_ic4))
    w_s4 <- t(w_i) %*% s_ic4
    y_w_s2 <- t(y_ic) %*% (w_i * s_ic2)
    MVM <- MVM + as.numeric(w_s4 - b_i * (w_s4)^2) * d_ic %*% t(d_ic)
    MVy <- MVy + as.numeric(y_w_s2 - b_i * w_s4 * y_w_s2) * d_ic
  }
  return(list(Beta = solve(MVM) %*% MVy, MVM = MVM))
}

Beta_update_cell_covar <- function(y_i, M_i, ind_cell, seq_2, seq_3, seq_4, sigma, mu2, mu_sigma, eta, tau) {
  MVM <- 0
  MVy <- 0
  for (i in seq_along(ind_cell)) {
    M_ic<-M_i[ind_cell[[i]],]
    y_ic<-y_i[ind_cell[[i]]]
    s_ic2<-seq_2[ind_cell[[i]]]
    s_ic3 <- seq_3[ind_cell[[i]]]
    s_ic4<-seq_4[ind_cell[[i]]]
    sigma_ij <- sigma[ind_cell[[i]]]
    mu2_ij <- mu2[ind_cell[[i]]]
    mu_sigma_ij <- mu_sigma[ind_cell[[i]]]
    w_i <- 1 / (s_ic2 * sigma_ij + s_ic2 * mu2_ij + s_ic3 * mu_sigma_ij +s_ic4 * tau)
    b_i <- as.vector(eta / (1 + eta * w_i %*% s_ic4))
    V_i<-diag(w_i)-b_i*(s_ic2*w_i)%*%t(s_ic2*w_i)
    MVM<-MVM+t(M_ic)%*%V_i%*%M_ic
    MVy<-MVy+t(M_ic)%*%V_i%*%y_ic
  }
  return(list(Beta = solve(MVM) %*% MVy, MVM = MVM))
}

compute_V_beta <- function(e_i, ind_cell, M_i, seq_2, seq_3, seq_4, sigma, mu2, mu_sigma, eta, tau, MVM) {
  MVe2 <- 0
  for (i in seq_along(ind_cell)) {
    M_ic <- if (length(ind_cell[[i]]) == 1) t(as.matrix(M_i[ind_cell[[i]], ])) else M_i[ind_cell[[i]], ]
    e_ic <- e_i[ind_cell[[i]]]
    s_ic2 <- seq_2[ind_cell[[i]]]
    s_ic3 <- seq_3[ind_cell[[i]]]
    s_ic4 <- seq_4[ind_cell[[i]]]
    sigma_ij <- sigma[ind_cell[[i]]]
    mu2_ij <- mu2[ind_cell[[i]]]
    mu_sigma_ij <- mu_sigma[ind_cell[[i]][1]]
    w_i <- 1 / (s_ic2 * sigma_ij + s_ic2 * mu2_ij + s_ic3 * mu_sigma_ij +s_ic4 * tau)
    b_i <- as.vector(eta / (1 + eta * w_i %*% s_ic4))
    V_i <- if (length(ind_cell[[i]]) == 1) {
      matrix(w_i - b_i * (s_ic2 * w_i)^2, 1, 1)
    } else {
      diag(w_i) - b_i * (s_ic2 * w_i) %*% t(s_ic2 * w_i)
    }
    MVe2 <- MVe2 + t(M_ic) %*% V_i %*% e_ic %*% t(e_ic) %*% V_i %*% M_ic
  }
  return(solve(MVM) %*% MVe2 %*% solve(MVM))
}

compute_quantile<-function(ind_cell, var1, var2){
  varx<-c()
  for (i in seq_along(ind_cell)){
    varx1 <- var1[ind_cell[[i]]] # weight based on gene1
    varx2 <- var2[ind_cell[[i]]] # weight based on gene2
    var <- as.vector(outer(varx1*varx2,varx1*varx2))
    varx<-c(varx,var)
  }
  q1<-quantile(as.vector(varx), probs = 0.25)
  q3<-quantile(as.vector(varx), probs = 0.75)
  return(list(q1 = q1, q3 = q3))
}

CORE_QTL_wls_R <- function(X, Geno, Bar, seq_depth, Covar = NULL, Cell_covar = NULL, quantile_adj = FALSE, converge_crt = 1e-5, max_iter = 15, scale = TRUE, eta_in = NULL, tau_in = NULL) {
  
  n_cell = nrow(Bar) # total number of cells
  n_gene = ncol(X)
  n_ind = length(unique(Bar[,1]))
  # match Geno with Bar$ind_ID
  ind_match <- match(unique(Bar$ind_ID), rownames(Geno))
  Geno <- Geno[ind_match, ]
  if (!is.null(Covar)){Covar<-as.data.frame(Covar[ind_match, ])}
  # group X from the same individual together and reorder seq_depth
  cell_match <- match(Bar$cell_ID, rownames(X))
  X <- X[cell_match, ]
  if (!is.null(Cell_covar)){Cell_covar<-as.data.frame(Cell_covar[cell_match, ])}
  seq_depth<-as.vector(seq_depth[,1])
  seq_depth <- seq_depth[cell_match]
  
  # get a matching list of indexes and order it by indexes
  ind_cell<- split(seq_along(cell_match), Bar$ind_ID)
  ind_cell <- ind_cell[order(sapply(ind_cell, min))]
  # match genotypes
  seq_2<-seq_depth^2
  seq_3<-seq_depth^3
  seq_4<-seq_depth^4
  
  # dimension check
  if(nrow(X) != length(seq_depth)){
    stop('The length of the sequencing depth must match the number of cells.')
  }
  if(!identical(rownames(X), Bar$cell_ID)){
    X <- X[rownames(X) %in% Bar$cell_ID, , drop = FALSE]
    Bar <- Bar[Bar$cell_ID %in% rownames(X), , drop = FALSE]
  } # match the cells in barcode and X if they are not matched
  if(length(unique(Bar$ind_ID))!=length(Geno)){
    stop('# of subject of genotype need to match # of subject in scRNA-seq.')
  }
  
  #total cov estimator
  n_ind_cell <- sapply(ind_cell, length)
  
  # prepare M_i/m_i
  m_i <- as.matrix(cbind(rep(1, n_cell),rep(Geno, times= n_ind_cell)))
  if (!is.null(Covar)) {
    m_i <- as.matrix(cbind(m_i, Covar[rep(1:nrow(Covar), times = n_ind_cell), ]))
  }
  if (!is.null(Cell_covar)) {
    m_i <- as.matrix(cbind(m_i, Cell_covar))
  }
  if(scale== TRUE){
    m_i[,-1]<-scale(m_i[, -1], center = TRUE, scale = TRUE)
  }
  M_i <- as.matrix(seq_2*m_i)
  
  mu_sig<-CSCORE_IRLS_cpp(X, seq_depth, m_i[,-1], return_all = TRUE)
  mu_exp<-m_i%*%mu_sig$mu_beta
  sig_ij<-m_i%*%mu_sig$sigma2_beta
  
  # prepare other parameters
  X_centered<-X-mu_exp*seq_depth
  y_i<-X_centered[,1]*X_centered[,2]
  mu2<-mu_exp[,1]*mu_exp[,2]
  mu_sigma<-mu_exp[,1]*sig_ij[,2]+mu_exp[,2]*sig_ij[,1]
  
  # get estimator beta
  Beta_0<-solve(t(M_i)%*% M_i)%*%t(M_i)%*%y_i
  
  # prepare the variance estimates for 2 genes
  var1<-seq_2*sig_ij[,1]+seq_depth*mu_exp[,1]
  var2<-seq_2*sig_ij[,2]+seq_depth*mu_exp[,2]
  
  if (all(is.na(var1)) && all(is.na(var2))) {
    var1 <- var2 <- rep(1, length(seq_depth))
  }
  varx_d <-var1^2*var2^2 # WLS weight for tau and (diagnal-only)
  if (quantile_adj){
    quants<-compute_quantile(ind_cell, var1, var2)
    q1 <-quants$q1
    q3 <-quants$q3
    varx_d<-pmax(pmin(varx_d, q3), q1) # adjusting for quantiles of weights (tau_sq_wls)
  }
  
  wseq_8 <- sum(seq_depth^8 / varx_d)
  
  Beta <- Beta_0
  # print(Beta_0)
  delta <- Inf
  j <- 0
  # IRLS to get the GEE estimate of Beta
  while (delta > converge_crt && j <= max_iter) {
    sigma <- m_i %*% Beta
    e_i <- y_i - M_i %*% Beta
    
    eta <- eta_sq_wls(e_i, ind_cell, seq_2, seq_4, var1 ,var2, quantile_adj, q1, q3)
    tau<-tau_sq_wls(e_i, seq_2, seq_3, seq_4, wseq_8, varx_d, sigma, mu2, mu_sigma) - eta
    
    
    if(!is.null(eta_in)){eta <-eta_in}
    if(!is.null(tau_in)){tau <-tau_in}
    
    if(!is.null(Cell_covar)){
      beta_out <- Beta_update_cell_covar(y_i, M_i, ind_cell, seq_2, seq_3, seq_4, sigma, mu2, mu_sigma, eta, tau)
    }else{
      beta_out <- Beta_update(y_i, m_i, ind_cell, seq_2, seq_3, seq_4, sigma, mu2, mu_sigma, eta, tau)
    }
    Beta_new <- beta_out$Beta
    
    delta <- sqrt(sum((Beta_new - Beta)^2) / sum(Beta^2))
    if (is.na(delta)) {
      print(eta); print(tau); print(Beta_new)
      break
    }
    
    Beta <- Beta_new
    j <- j + 1
    #     print(j)
    # print(Beta)
  }
  
  if (j == max_iter+1) {
    print(paste("Failed to converge for",colnames(X)[1], "and", colnames(X)[2], "after", max_iter, "iterations."))
  }
  
  sigma <- m_i %*% Beta
  e_i <- y_i - M_i %*% Beta
  V_beta <- compute_V_beta(e_i, ind_cell, M_i, seq_2, seq_3, seq_4, sigma, mu2, mu_sigma, eta, tau, beta_out$MVM)
  
  data.frame(
    Beta0 = Beta[1],
    Beta1 = Beta[2],
    Var0 = V_beta[1, 1],
    Var1 = V_beta[2, 2],
    Cov = V_beta[1, 2],
    z_stat = Beta[2] / sqrt(V_beta[2, 2]),
    eta = eta,
    tau =tau,
    conv = j <= max_iter
  )
}

CORE_QTL_wls_cpp <- function(X, Geno, Bar, seq_depth, Covar = NULL, Cell_covar = NULL, quantile_adj = FALSE, converge_crt = 1e-5, max_iter = 15, scale = TRUE) {
  
  n_cell = nrow(Bar) # total number of cells
  n_gene = ncol(X)
  n_ind = length(unique(Bar[,1]))
  # match Geno with Bar$ind_ID
  ind_match <- match(unique(Bar$ind_ID), rownames(Geno))
  Geno <- Geno[ind_match, ]
  if (!is.null(Covar)){Covar<-as.matrix(Covar[ind_match, ])}
  # group X from the same individual together and reorder seq_depth
  cell_match <- match(Bar$cell_ID, rownames(X))
  X <- X[cell_match, ]
  if (!is.null(Cell_covar)){Cell_covar<-as.data.frame(Cell_covar[cell_match, ])}
  seq_depth<-as.vector(seq_depth[,1])
  seq_depth <- seq_depth[cell_match]
  
  # get a matching list of indexes and order it by indexes
  ind_cell<- split(seq_along(cell_match), Bar$ind_ID)
  ind_cell <- ind_cell[order(sapply(ind_cell, min))]
  # match genotypes
  seq_2<-seq_depth^2
  seq_3<-seq_depth^3
  seq_4<-seq_depth^4
  
  # dimension check
  if(nrow(X) != length(seq_depth)){
    stop('The length of the sequencing depth must match the number of cells.')
  }
  if(!identical(rownames(X), Bar$cell_ID)){
    X <- X[rownames(X) %in% Bar$cell_ID, , drop = FALSE]
    Bar <- Bar[Bar$cell_ID %in% rownames(X), , drop = FALSE]
  } # match the cells in barcode and X if they are not matched
  if(length(unique(Bar$ind_ID))!=length(Geno)){
    stop('# of subject of genotype need to match # of subject in scRNA-seq.')
  }
  
  #total cov estimator
  n_ind_cell <- sapply(ind_cell, length)
  
  # prepare M_i/m_i
  m_i <- as.matrix(cbind(rep(1, n_cell),rep(Geno, times= n_ind_cell)))
  if (!is.null(Covar)) {
    m_i <- as.matrix(cbind(m_i, Covar[rep(1:nrow(Covar), times = n_ind_cell), ]))
  }
  if (!is.null(Cell_covar)) {
    m_i <- as.matrix(cbind(m_i, Cell_covar))
  }
  if(scale == TRUE){
    m_i[,-1]<-scale(m_i[, -1], center = TRUE, scale = TRUE)
  }
  M_i <- as.matrix(seq_2*m_i)
  
  mu_sig<-CSCORE_IRLS_cpp(as.matrix(X), seq_depth, m_i[,-1], return_all = TRUE)
  mu_exp<-m_i%*%mu_sig$mu_beta
  sig_ij<-m_i%*%mu_sig$sigma2_beta
  
  # prepare other parameters
  X_centered<-X-mu_exp*seq_depth
  y_i<-X_centered[,1]*X_centered[,2]
  mu2<-mu_exp[,1]*mu_exp[,2]
  mu_sigma<-mu_exp[,1]*sig_ij[,2]+mu_exp[,2]*sig_ij[,1]
  
  # get estimator beta
  Beta_0<-solve(t(M_i)%*% M_i)%*%t(M_i)%*%y_i
  
  # prepare the variance estimates for 2 genes
  var1<-seq_2*sig_ij[,1]+seq_depth*mu_exp[,1]
  var2<-seq_2*sig_ij[,2]+seq_depth*mu_exp[,2]
  
  if (all(is.na(var1)) && all(is.na(var2))) {
    var1 <- var2 <- rep(1, length(seq_depth))
  }
  varx_d <-var1^2*var2^2 # WLS weight for tau and omega (diagnal-only)
  if (quantile_adj){
    quants<-compute_quantile_cpp(ind_cell, var1, var2)
    q1 <-quants$q1
    q3 <-quants$q3
    varx_d<-pmax(pmin(varx_d, q3), q1) # adjusting for quantiles of weights (tau_omega_wls)
  }
  
  wseq_8 <- sum(seq_depth^8 / varx_d)
  
  Beta <- Beta_0
  delta <- Inf
  j <- 0
  # IRLS to get the GEE estimate of Beta
  while (delta > converge_crt && j <= max_iter) {
    sigma <- m_i %*% Beta
    e_i <- y_i - M_i %*% Beta
    if(quantile_adj){
      eta <- eta_sq_wls_cpp(e_i, ind_cell, seq_2, seq_4, var1 ,var2, quantile_adj, q1, q3)
    } else{
      eta <- eta_sq_wls_cpp(e_i, ind_cell, seq_2, seq_4, var1 ,var2, quantile_adj)
    }
    tau<-tau_sq_wls_cpp(e_i, seq_2, seq_3, seq_4, wseq_8, varx_d, sigma, mu2, mu_sigma) -eta
    
    if(!is.null(Cell_covar)){
      beta_out <- Beta_update_cell_covar_cpp(y_i, M_i, ind_cell, seq_2,seq_3, seq_4, sigma, mu2, mu_sigma, eta, tau)
    }else{
      beta_out <- Beta_update_cpp(y_i, m_i, ind_cell, seq_2, seq_3, seq_4, sigma, mu2, mu_sigma, eta, tau)
    }
    Beta_new <- beta_out$Beta
    
    delta <- sqrt(sum((Beta_new - Beta)^2) / sum(Beta^2))
    if (is.na(delta)) {
      print(eta); print(tau); print(Beta_new)
      break
    }
    
    Beta <- Beta_new
    j <- j + 1
  }
  
  if (j == max_iter+1) {
    print(paste("Failed to converge for",colnames(X)[1], "and", colnames(X)[2], "after", max_iter, "iterations."))
  }
  
  sigma <- m_i %*% Beta
  e_i <- y_i - M_i %*% Beta
  V_beta <- compute_V_beta_cpp(e_i, ind_cell, M_i, seq_2, seq_3, seq_4, sigma, mu2, mu_sigma, eta, tau,  beta_out$MVM)
  
  data.frame(
    Beta0 = Beta[1],
    Beta1 = Beta[2],
    Var0 = V_beta[1, 1],
    Var1 = V_beta[2, 2],
    Cov = V_beta[1, 2],
    z_stat = Beta[2] / sqrt(V_beta[2, 2]),
    conv = j <= max_iter
  )
}