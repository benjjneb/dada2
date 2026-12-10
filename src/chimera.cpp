#include "dada.h"
#include <Rcpp.h>
#include <RcppParallel.h>
#include <algorithm>
#include <vector>
using namespace Rcpp;
// [[Rcpp::depends(RcppParallel)]]

int get_ham_endsfree(const char *seq1, const char *seq2);
void get_lr(char **al, int &left, int &right, int &left_oo, int &right_oo, bool allow_one_off, int max_shift);

//------------------------------------------------------------------
// Determines whether sq is a perfect bimera of some combination from pars.
// 
// @param sq The query DNA sequence.
// @param pars Potential bimeric "parents".
// @param max_shift A \code{integer(1)} of the maximum alignment shift allowed.
// 
// [[Rcpp::export]]
bool C_is_bimera(std::string sq, std::vector<std::string> pars, bool allow_one_off, int min_one_off_par_dist, int match, int mismatch, int gap_p, int max_shift) {
  int i, left, right, left_oo, right_oo;
  char **al;
  int max_left=0, max_right=0;
  int oo_max_left=0, oo_max_right=0, oo_max_left_oo=0, oo_max_right_oo=0;
  bool rval = false;
  
  for(i=0;i<pars.size() && rval==false;i++) {
    al = nwalign_vectorized2(sq.c_str(), sq.length(), pars[i].c_str(), pars[i].length(), (int16_t) match, (int16_t) mismatch, (int16_t) gap_p, 0, max_shift);  // Remember, alignments must be freed!
    get_lr(al, left, right, left_oo, right_oo, allow_one_off, max_shift);
    
    if((left+right) >= sq.size()) { // Toss id/pure-shift/internal-indel "parents"
      continue;
    }
    if(left > max_left) { max_left=left; }
    if(right > max_right) { max_right=right; }
    
    // Need to evaluate whether parents are allowed for one-off models
    if(allow_one_off && get_ham_endsfree(al[0], al[1]) >= min_one_off_par_dist) {
      if(left > oo_max_left) { oo_max_left=left; }
      if(right > oo_max_right) { oo_max_right=right; }
      if(left_oo > oo_max_left_oo) { oo_max_left_oo=left_oo; }
      if(right_oo > oo_max_right_oo) { oo_max_right_oo=right_oo; }
    }
    
    // Found bimeric model?
    if((max_right+max_left)>=sq.size()) {
      rval = true;
    }
    if(allow_one_off) {
      if((oo_max_left+oo_max_right_oo)>=sq.size() || (oo_max_left_oo+oo_max_right)>=sq.size()) {
        rval=true;
      }
    }
    free(al[0]);
    free(al[1]);
    free(al);
  }
  
  return(rval);
}

struct SparseParentEntry {
  double val;
  int col;
  bool operator<(const SparseParentEntry &other) const { return val > other.val; }
};

struct BimeraTableParallel : public RcppParallel::Worker
{
  const int *col_ptr;
  const int *row_ind;
  const double *vals;
  const std::vector<size_t> &row_ptr;
  const std::vector<SparseParentEntry> &row_pars;
  const std::vector<std::string> &seqs;
  int ncol;

  RcppParallel::RVector<int> C_flags;
  RcppParallel::RVector<int> C_sams;

  double min_fold;
  bool allow_one_off;
  int min_one_off_par_dist;
  int match, mismatch, gap_p, max_shift;

  BimeraTableParallel(const int *col_ptr, const int *row_ind, const double *vals,
                      const std::vector<size_t> &row_ptr, const std::vector<SparseParentEntry> &row_pars,
                      const std::vector<std::string> &seqs, int ncol,
                      Rcpp::IntegerVector flags, Rcpp::IntegerVector sams,
                      double min_fold, bool allow_one_off, int min_one_off_par_dist,
                      int match, int mismatch, int gap_p, int max_shift)
    : col_ptr(col_ptr), row_ind(row_ind), vals(vals), row_ptr(row_ptr), row_pars(row_pars),
      seqs(seqs), ncol(ncol), C_flags(flags), C_sams(sams),
      min_fold(min_fold), allow_one_off(allow_one_off), min_one_off_par_dist(min_one_off_par_dist),
      match(match), mismatch(mismatch), gap_p(gap_p), max_shift(max_shift) {}

  void operator()(std::size_t begin, std::size_t end) {
    int left, right, left_oo, right_oo;
    char **al;
    std::vector<int> seen_gen(ncol, -1);
    std::vector<int> lefts(ncol);
    std::vector<int> rights(ncol);
    std::vector<int> lefts_oo(allow_one_off ? ncol : 0);
    std::vector<int> rights_oo(allow_one_off ? ncol : 0);
    std::vector<unsigned char> allowed(allow_one_off ? ncol : 0);

    for(std::size_t j=begin;j<end;j++) {
      int nsam = 0, nflag = 0;
      int sqlen = (int) seqs[j].size();
      int gen = (int) j;

      for(int idx=col_ptr[j]; idx<col_ptr[j+1]; idx++) {
        double val_ij = vals[idx];
        if(val_ij <= 0.0) { continue; }
        int i = row_ind[idx];
        nsam++;
        int max_left = 0, max_right = 0;
        int oo_max_left = 0, oo_max_right = 0, oo_max_left_oo = 0, oo_max_right_oo = 0;
        double thresh = min_fold * val_ij;

        for(size_t p=row_ptr[i]; p<row_ptr[i+1]; p++) {
          if(row_pars[p].val <= thresh) { break; }
          int k = row_pars[p].col;
          if(seen_gen[k] != gen) {
            al = nwalign_vectorized2(seqs[j].c_str(), seqs[j].length(), seqs[k].c_str(), seqs[k].length(), (int16_t) match, (int16_t) mismatch, (int16_t) gap_p, 0, max_shift);
            unsigned char is_allowed = 0;
            get_lr(al, left, right, left_oo, right_oo, allow_one_off, max_shift);
            if(allow_one_off && get_ham_endsfree(al[0], al[1]) >= min_one_off_par_dist) {
              is_allowed = 1;
            }
            if((left+right) < sqlen) {
              lefts[k] = left;
              rights[k] = right;
              if(allow_one_off) {
                lefts_oo[k] = left_oo;
                rights_oo[k] = right_oo;
                allowed[k] = is_allowed;
              }
            } else {
              lefts[k] = 0;
              rights[k] = 0;
              if(allow_one_off) {
                lefts_oo[k] = 0;
                rights_oo[k] = 0;
                allowed[k] = is_allowed;
              }
            }
            free(al[0]);
            free(al[1]);
            free(al);
            seen_gen[k] = gen;
          }
          if(lefts[k] > max_left) { max_left = lefts[k]; }
          if(rights[k] > max_right) { max_right = rights[k]; }
          if(allow_one_off && allowed[k]) {
            if(lefts[k] > oo_max_left) { oo_max_left = lefts[k]; }
            if(rights[k] > oo_max_right) { oo_max_right = rights[k]; }
            if(lefts_oo[k] > oo_max_left_oo) { oo_max_left_oo = lefts_oo[k]; }
            if(rights_oo[k] > oo_max_right_oo) { oo_max_right_oo = rights_oo[k]; }
          }
        }

        if((max_right+max_left) >= sqlen) {
          nflag++;
        } else if(allow_one_off) {
          if((oo_max_left+oo_max_right_oo) >= sqlen || (oo_max_left_oo+oo_max_right) >= sqlen) {
            nflag++;
          }
        }
      }

      C_flags[j] = nflag;
      C_sams[j] = nsam;
    }
  }
};

// [[Rcpp::export]]
Rcpp::DataFrame C_table_bimera2(Rcpp::S4 mat, std::vector<std::string> seqs, double min_fold, int min_abund, bool allow_one_off, int min_one_off_par_dist, int match, int mismatch, int gap_p, int max_shift) {
  if(!mat.is("dgCMatrix")) Rcpp::stop("Expected a dgCMatrix sparse matrix.");
  Rcpp::IntegerVector dims = mat.slot("Dim");
  int nrow = dims[0], ncol = dims[1];
  Rcpp::IntegerVector col_ptr = mat.slot("p");
  Rcpp::IntegerVector row_ind = mat.slot("i");
  Rcpp::NumericVector vals = mat.slot("x");
  if(nrow < 0 || ncol < 0 || (size_t)seqs.size() != (size_t)ncol) Rcpp::stop("Invalid sparse sequence table dimensions.");
  if(col_ptr.size() != (R_xlen_t)ncol + 1 || row_ind.size() != vals.size()) Rcpp::stop("Invalid dgCMatrix structure.");
  const int *cp = col_ptr.begin();
  const int *ri = row_ind.begin();
  const double *vx = vals.begin();
  R_xlen_t nnz = vals.size();
  if(cp[0] != 0 || cp[ncol] != nnz) Rcpp::stop("Invalid dgCMatrix column pointers.");

  std::vector<size_t> row_ptr((size_t)nrow + 1, 0);
  for(int k=0; k<ncol; k++) {
    if(cp[k] > cp[k+1]) Rcpp::stop("Non-monotonic dgCMatrix column pointers.");
    for(int idx=cp[k]; idx<cp[k+1]; idx++) {
      int r = ri[idx];
      if(r < 0 || r >= nrow) Rcpp::stop("Out-of-bounds dgCMatrix row index.");
      if(vx[idx] > 0.0 && vx[idx] >= (double)min_abund) {
        row_ptr[(size_t)r + 1]++;
      }
    }
  }
  for(int i=0; i<nrow; i++) {
    row_ptr[(size_t)i + 1] += row_ptr[(size_t)i];
  }

  std::vector<SparseParentEntry> row_pars(row_ptr[(size_t)nrow]);
  std::vector<size_t> cursor = row_ptr;
  for(int k=0; k<ncol; k++) {
    for(int idx=cp[k]; idx<cp[k+1]; idx++) {
      double v = vx[idx];
      if(v > 0.0 && v >= (double)min_abund) {
        size_t pos = cursor[(size_t)ri[idx]]++;
        row_pars[pos].val = v;
        row_pars[pos].col = k;
      }
    }
  }
  for(int i=0; i<nrow; i++) {
    std::sort(row_pars.begin() + row_ptr[i], row_pars.begin() + row_ptr[i+1]);
  }

  Rcpp::IntegerVector flags(ncol, 0);
  Rcpp::IntegerVector sams(ncol, 0);
  if(ncol > 0 && nrow > 0) {
    BimeraTableParallel bimParallel(cp, ri, vx, row_ptr, row_pars, seqs, ncol, flags, sams,
                                    min_fold, allow_one_off, min_one_off_par_dist,
                                    match, mismatch, gap_p, max_shift);
    RcppParallel::parallelFor(0, ncol, bimParallel);
  }
  return(Rcpp::DataFrame::create(_["nflag"]=flags, _["nsam"]=sams));
}

// Internal function to get hamming distance between aligned seqs
//  without counting end gaps
int get_ham_endsfree(const char *seq1, const char *seq2) {
  int i, j, pos, ham;
  size_t len=strlen(seq2);
  bool gap1, gap2;
  // Find start of internal part of alignment
  i=0;
  gap1 = (seq1[i]=='-'); 
  gap2 = (seq2[i]=='-');
  while(gap1 || gap2) {
    i++;
    gap1 = (gap1 && (seq1[i]=='-'));
    gap2 = (gap2 && (seq2[i]=='-'));
  }
  // Find end of internal part of alignment
  j=len-1;
  gap1 = (seq1[j]=='-'); 
  gap2 = (seq2[j]=='-');
  while(gap1 || gap2) {
    j--;
    gap1 = (gap1 && (seq1[j]=='-'));
    gap2 = (gap2 && (seq2[j]=='-'));
  }
  // Calculate hamming distance over internal part
  ham=0;
  for(pos=i;pos<=j;pos++) {
    if(seq1[pos] != seq2[pos]) { ham++; }
  }
  return(ham);
}

// Internal function to get left and right overlaps, 
//   with or without allowing one mismatch
void get_lr(char **al, int &left, int &right, int &left_oo, int &right_oo, bool allow_one_off, int max_shift) {
  size_t len = strlen(al[0]);
  int pos=0; left=0;
  while(al[0][pos] == '-' && pos<len) {
    pos++; // Scan in until query starts
  }
  while(al[1][pos] == '-' && pos<max_shift) {
    pos++; left++; // Credit as ends-free coverage until parent starts
  }
  while(pos<len && al[0][pos] == al[1][pos]) {
    pos++; left++; // Credit as covered until a mismatch
  }
  if(allow_one_off) {
    // Step forward, and credit to one-off further matches (and this mismatch if not a gap)
    left_oo = left;
    pos++;
    if(pos<len && al[0][pos] != '-') { left_oo++; }
    while(pos<len && al[0][pos] == al[1][pos]) {
      pos++; left_oo++;
    }
  }
  
  pos=len-1; right=0;
  while(al[0][pos] == '-' && pos >= 0) { 
    pos--;
  }
  while(al[1][pos] == '-' && pos>+(len-max_shift)) {
    pos--; right++;
  }
  while(pos>=0 && al[0][pos] == al[1][pos]) {
    pos--; right++;
  }
  if(allow_one_off) {
    // Step forward, and credit to one-off further matches (and this mismatch if not a gap)
    right_oo = right;
    pos--;
    if(pos>=0 && al[0][pos] != '-') { right_oo++; }
    while(pos>=0 && al[0][pos] == al[1][pos]) {
      pos--; right_oo++;
    }
  }
}
