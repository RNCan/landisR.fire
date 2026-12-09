// 251: expand landisR compact state to the exact public cohort data.frame.
// No change in stochastic behaviour, species, cohort order, or biomass values.
// [[Rcpp::plugins(cpp11)]]
#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
Rcpp::DataFrame basefire_expand_cohorts_251(
    Rcpp::List states, Rcpp::IntegerVector cell_state,
    Rcpp::IntegerVector cell_ids, Rcpp::IntegerVector rows,
    Rcpp::IntegerVector cols, Rcpp::CharacterVector ecoregions) {
#include <landisR/251_state_expand_body.inc>
}
