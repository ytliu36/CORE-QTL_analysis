#include <RcppArmadillo.h>
using namespace Rcpp;
using namespace arma;
// [[Rcpp::depends(RcppArmadillo)]]


// [[Rcpp::export]]
double eta_sq_wls_cpp(NumericVector e_i, List ind_cell,
                      NumericVector seq_2, NumericVector seq_4,
                      NumericVector var1, NumericVector var2,
                      bool quantile_adj, double q1 = NA_REAL, double q3 = NA_REAL) {
  
  double eta_num = 0.0, eta_den = 0.0;

  for (int i = 0; i < ind_cell.size(); ++i) {
    IntegerVector idx = ind_cell[i];
    int len = idx.size();

    arma::vec e_ic(len), s_ic2(len), s_ic4(len), varx1(len), varx2(len);
    for (int j = 0; j < len; ++j) {
      int id = idx[j] - 1;
      e_ic[j] = e_i[id];
      s_ic2[j] = seq_2[id];
      s_ic4[j] = seq_4[id];
      varx1[j] = var1[id];
      varx2[j] = var2[id];
     }
    
    arma::mat varx_outer = (varx1 % varx2) * arma::trans(varx1 % varx2);
    if (quantile_adj && !R_IsNA(q1) && !R_IsNA(q3)) {
      varx_outer = clamp(varx_outer, q1, q3);
    }
    
    arma::mat num = (e_ic % s_ic2) * arma::trans(e_ic % s_ic2) / varx_outer;
    arma::mat den = s_ic4 * arma::trans(s_ic4) / varx_outer;

    eta_num += arma::accu(num) - arma::trace(num);
    eta_den += arma::accu(den) - arma::trace(den);
   }
  
  return eta_num / eta_den;
  }



// [[Rcpp::export]]
double eta_sq_wls_new_cpp(NumericVector e_i,
                          List ind_cell,
                          NumericVector seq_2,
                          NumericVector seq_4,
                          NumericVector seq_8,
                          NumericVector var1,
                          NumericVector var2) {
  int n_ind = ind_cell.size();
  int n_cell = e_i.size();

  arma::mat G(n_ind, n_cell, arma::fill::zeros);

  // Construct G matrix (indicator of individual-to-cell membership)
  for (int i = 0; i < n_ind; ++i) {
    IntegerVector idx = ind_cell[i];
    for (int j = 0; j < idx.size(); ++j) {
      int cell_idx = idx[j] - 1;  // 1-based to 0-based
      if (cell_idx >= 0 && cell_idx < n_cell) {
        G(i, cell_idx) = 1.0;
      }
    }
  }

  arma::vec v1 = Rcpp::as<arma::vec>(var1);
  arma::vec v2 = Rcpp::as<arma::vec>(var2);

  arma::vec term1 = Rcpp::as<arma::vec>(seq_4) / (v1 % v2);
  arma::vec term2 = Rcpp::as<arma::vec>(seq_8) / (v1 % v1 % v2 % v2);
  arma::vec num_vec = G * term1;
  double den = arma::accu(num_vec % num_vec) - arma::accu(G * term2);

  arma::vec e = Rcpp::as<arma::vec>(e_i);
  arma::vec t1 = (e % Rcpp::as<arma::vec>(seq_2)) / (v1 % v2);
  arma::vec t2 = (e % e % Rcpp::as<arma::vec>(seq_4)) / (v1 % v1 % v2 % v2);
  arma::vec den_vec = G * t1;
  double num = arma::accu(den_vec % den_vec) - arma::accu(G * t2);

  return num / den;
}

// [[Rcpp::export]]
double tau_sq_wls_cpp(arma::vec e_i, arma::vec seq_2, arma::vec seq_3, arma::vec seq_4,
                      double wseq_8, arma::vec varx_d, 
                      arma::vec sigma, arma::vec mu2, arma::vec mu_sigma){
  
  arma::vec e_sig_eta = (arma::square(e_i) - seq_2 % sigma - seq_2 % mu2 - seq_3 % mu_sigma) / varx_d;
  double tau = arma::sum(e_sig_eta % seq_4) / wseq_8;
  
  return tau;
}



// [[Rcpp::export]]
List Beta_update_cpp(NumericVector y_i, NumericMatrix m_i, List ind_cell,
                     NumericVector seq_2, NumericVector seq_3, NumericVector seq_4,
                     NumericVector sigma, NumericVector mu2, NumericVector mu_sigma,
                     double eta, double tau) {

  int p = m_i.ncol();
  arma::mat MVM(p, p, arma::fill::zeros);
  arma::vec MVy(p, arma::fill::zeros);

  for (int i = 0; i < ind_cell.size(); ++i) {
    IntegerVector idx = ind_cell[i];
    int len = idx.size();
  
    if (len == 0) continue;
  
    int first_idx = idx[0] - 1; // adjust for 1-based R indexing
  
    arma::rowvec d_ic = arma::rowvec(m_i.ncol());
    for (int j = 0; j < p; ++j) {
      d_ic[j] = m_i(first_idx, j);
    }
  
    arma::vec y_ic(len), s_ic2(len), s_ic3(len), s_ic4(len);
    for (int j = 0; j < len; ++j) {
      int id = idx[j] - 1;  // 1-based to 0-based index
      y_ic[j] = y_i[id];
      s_ic2[j] = seq_2[id];
      s_ic3[j] = seq_3[id];
      s_ic4[j] = seq_4[id];
    }

    double sigma_ij = sigma[first_idx];
    double mu2_ij = mu2[first_idx];
    double mu_sigma_ij = mu_sigma[first_idx];
  
    arma::vec w_i = 1 / (s_ic2 * sigma_ij + s_ic2 * mu2_ij + s_ic3 * mu_sigma_ij + s_ic4 * tau);
    double w_s4 = arma::dot(w_i, s_ic4);
    double b_i = eta / (1 + eta * w_s4);
    double y_w_s2 = arma::dot(y_ic % s_ic2, w_i);
  
    MVM += (w_s4 - b_i * w_s4 * w_s4) * (d_ic.t() * d_ic);
    MVy += (y_w_s2 - b_i * w_s4 * y_w_s2) * d_ic.t();
  }

  // Solve or fallback
  arma::vec Beta;
  bool success = arma::solve(Beta, MVM, MVy);

  if (!success) {
    Rcpp::stop("Matrix inversion failed: MVM is singular.");
  }
  
  return List::create(Named("Beta") = Beta, Named("MVM") = MVM);
  
}



// [[Rcpp::export]]
List Beta_update_cell_covar_cpp(
    const arma::vec& y_i,
    const arma::mat& M_i,
    const List& ind_cell,
    const arma::vec& seq_2,
    const arma::vec& seq_3,
    const arma::vec& seq_4,
    const arma::vec& sigma,
    const arma::vec& mu2,
    const arma::vec& mu_sigma,
    double eta,
    double tau
) {
  int p = M_i.n_cols;
  arma::mat MVM(p, p, arma::fill::zeros);
  arma::vec MVy(p, arma::fill::zeros);

  for (int i = 0; i < ind_cell.size(); ++i) {
    IntegerVector idx_r = ind_cell[i];
    int n = idx_r.size();
    arma::uvec idx(n);
    
    for (int j = 0; j < n; ++j) {
      idx[j] = idx_r[j] - 1;  // convert R index to 0-based C++ index
    }
  
    arma::mat M_ic = M_i.rows(idx);
    arma::vec y_ic = y_i.elem(idx);
    arma::vec s_ic2 = seq_2.elem(idx);
    arma::vec s_ic3 = seq_3.elem(idx);
    arma::vec s_ic4 = seq_4.elem(idx);
    arma::vec sigma_ij =sigma.elem(idx);
    arma::vec mu2_ij = mu2.elem(idx);
    arma::vec mu_sigma_ij = mu_sigma.elem(idx);
  
    arma::vec w_i = 1.0 / (s_ic2 % sigma_ij + s_ic2 % mu2_ij + s_ic3 % mu_sigma_ij + s_ic4 * tau);
    double b_i = eta / (1.0 + eta * arma::dot(w_i, s_ic4));
  
    arma::mat V_i = arma::diagmat(w_i) - b_i * (s_ic2 % w_i) * (s_ic2 % w_i).t();
  
    MVM += M_ic.t() * V_i * M_ic;
    MVy += M_ic.t() * V_i * y_ic;
  }
  
  arma::vec Beta = arma::solve(MVM, MVy);
  
  return List::create(
    Named("Beta") = Beta,
    Named("MVM") = MVM
  );
}


// [[Rcpp::export]]
arma::mat compute_V_beta_cpp(
    const arma::vec& e_i,
    const std::vector< std::vector<int> >& ind_cell,
    const arma::mat& M_i,
    const arma::vec& seq_2,
    const arma::vec& seq_3,
    const arma::vec& seq_4,
    const arma::vec& sigma,
    const arma::vec& mu2,
    const arma::vec& mu_sigma,
    double eta,
    double tau,
    const arma::mat& MVM) {
  
  int p = M_i.n_cols;
  arma::mat MVe2(p, p, arma::fill::zeros);
  
  for (size_t i = 0; i < ind_cell.size(); ++i) {
    const std::vector<int>& idx = ind_cell[i];
    int n = idx.size();
    if (n == 0) continue;
    
    arma::vec e_ic(n), s_ic2(n), s_ic3(n), s_ic4(n), sigma_ij(n), mu2_ij(n), mu_sigma_ij(n);
    arma::mat M_ic(n, p);
    
    for (int j = 0; j < n; ++j) {
      int k = idx[j] - 1;  
      e_ic[j] = e_i[k];
      s_ic2[j] = seq_2[k];
      s_ic3[j] = seq_3[k];
      s_ic4[j] = seq_4[k];
      sigma_ij[j] = sigma[k];
      mu2_ij[j] = mu2[k];
      mu_sigma_ij[j] = mu_sigma[k];
      M_ic.row(j) = M_i.row(k);
    }
    
    arma::vec w_i = 1.0 / (s_ic2 % (sigma_ij + mu2_ij) + s_ic3 % mu_sigma_ij + s_ic4 * tau);
    double b_i = eta / (1.0 + eta * arma::dot(w_i, s_ic4));
    
    arma::mat V_i;
    if (n == 1) {
      V_i = arma::mat(1, 1);
      V_i(0, 0) = w_i[0] - b_i * std::pow(s_ic2[0] * w_i[0], 2);
    } else {
      arma::vec outer_vec = s_ic2 % w_i;
      V_i = arma::diagmat(w_i) - b_i * (outer_vec * outer_vec.t());
    }
    
    arma::vec Ve_ic = V_i * e_ic;
    MVe2 += M_ic.t() * Ve_ic * Ve_ic.t() * M_ic;
  }
  
  arma::mat V_beta = arma::inv(MVM) * MVe2 * arma::inv(MVM);
  return V_beta;
}



// [[Rcpp::export]]
List compute_quantile_cpp(List ind_cell, NumericVector var1, NumericVector var2) {
  std::vector<double> varx;
  
  for (int i = 0; i < ind_cell.size(); ++i) {
    IntegerVector idx = ind_cell[i];
    for (int j = 0; j < idx.size(); ++j) {
      for (int k = 0; k < idx.size(); ++k) {
        int j_idx = idx[j] - 1;  // Convert to 0-based index
        int k_idx = idx[k] - 1;
        
        // Safety check: skip if out of bounds
        if (j_idx < 0 || j_idx >= var1.size() || k_idx < 0 || k_idx >= var1.size())
          continue;
        
        double vx = var1[j_idx] * var2[j_idx] * var1[k_idx] * var2[k_idx];
        varx.push_back(vx);
      }
    }
  }
  
  std::sort(varx.begin(), varx.end());
  int n = varx.size();
  double q1 = varx[floor(0.25 * n)];
  double q3 = varx[floor(0.75 * n)];
  
  return List::create(Named("q1") = q1, Named("q3") = q3);
}




// [[Rcpp::export]]
arma::mat construct_m_i_cpp(const List& ind_cell,
                            const NumericVector& Geno,
                            int n_cell,
                            Nullable<NumericMatrix> Covar = R_NilValue,
                            Nullable<NumericMatrix> Cell_covar = R_NilValue) {
  
  int n_covar = 0;
  int n_cell_covar = 0;
  
  NumericMatrix covar_mat;
  NumericMatrix cell_covar_mat;
  
  // Check and extract Covar if not NULL
  if (Covar.isNotNull()) {
    covar_mat = Covar.get();
    n_covar = covar_mat.ncol();
  }
  
  // Check and extract Cell_covar if not NULL
  if (Cell_covar.isNotNull()) {
    cell_covar_mat = Cell_covar.get();
    n_cell_covar = cell_covar_mat.ncol();
  }
  
  // Total number of columns in m_i: intercept + Geno + Covar + Cell_covar
  int n_col = 1 + 1 + n_covar + n_cell_covar;
  arma::mat m_i(n_cell, n_col, arma::fill::zeros);
  
  for (int i = 0; i < ind_cell.size(); ++i) {
    IntegerVector idx = ind_cell[i];  // R index is 1-based
    
    for (int j = 0; j < idx.size(); ++j) {
      int cell_idx = idx[j] - 1;  // Convert to 0-based index
      
      // Intercept and genotype
      m_i(cell_idx, 0) = 1.0;
      m_i(cell_idx, 1) = Geno[i];
      
      // Covar (if provided)
      if (n_covar > 0) {
        for (int k = 0; k < n_covar; ++k) {
          m_i(cell_idx, 2 + k) = covar_mat(i, k);
        }
      }
      
      // Cell_covar (if provided)
      if (n_cell_covar > 0) {
        for (int k = 0; k < n_cell_covar; ++k) {
          m_i(cell_idx, 2 + n_covar + k) = cell_covar_mat(cell_idx, k);
        }
      }
    }
  }
  
  return m_i;
}