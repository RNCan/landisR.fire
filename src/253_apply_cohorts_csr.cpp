// 253 | LANDIS-R: update only changed cohorts directly in compact CSR form.
// EXPERIMENTAL, never installed in the landisR repository.
// Preserve raw CSR state layout while matching the canonical R state-key semantics.
// Stable state ordering, exact cohort biomass values, no RNG usage.
// [[Rcpp::plugins(cpp11)]]
#include <Rcpp.h>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <string>
#include <algorithm>
#include <cmath>
#include <cstring>
using namespace Rcpp;

#include <landisR/253_csr_helpers.inc>

// [[Rcpp::export]]
Rcpp::List basefire_apply_csr_253(
    Rcpp::List old_store,
    Rcpp::IntegerVector old_state_eco,
    Rcpp::IntegerVector old_cell_state,
    Rcpp::IntegerVector active_ids,
    Rcpp::IntegerVector active_eco,
    Rcpp::DataFrame replacement,
    Rcpp::IntegerVector clear_cells,
    Rcpp::CharacterVector species_names,
    int species_base) {
  const bool preserve_order = false;
#include <landisR/253_apply_cohorts_body.inc>
}
