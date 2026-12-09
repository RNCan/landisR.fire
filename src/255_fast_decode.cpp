// 255 - Decode compact CSR into exact R cohort-state data.frames without
// per-state Rcpp DataFrame constructors or R-language loops.
// Based on per-site cohort-state access in LANDIS-II Base Fire C#.
// This function ONLY reads input; no random draws and no mutation.
// [[Rcpp::plugins(cpp11)]]
#include <Rcpp.h>
#include <cstring>
using namespace Rcpp;

// [[Rcpp::export]]
SEXP basefire_csr_decode_states_255(SEXP store_sexp, SEXP species_sexp,
                                    int species_base = 0) {
#include <landisR/255_fast_decode_body.inc>
}
