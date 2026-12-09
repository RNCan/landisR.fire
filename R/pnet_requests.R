# Internal PnET journal protocol v1. No additional RNG or forest edits.
.basefire_pnet_requests_legacy_274 <- function(result) {
  if (is.null(result$raw_events)) stop("PnET requires the native Fire event journal.")
  empty <- data.frame(visit=integer(),cell_id=integer(),species=character(),age=integer(),above=integer(),requested=integer(),prescription=character())
  rows <- lapply(result$raw_events, function(e) {
    a <- e$affected_cohorts
    if (!is.data.frame(a) || !all(c("cell_id","species_code","age","biomass") %in% names(a)))
      stop("Incomplete native Fire mortality journal.")
    if (!nrow(a)) return(empty)
    # A new visit at each contiguous site run, and at each fire event.
    data.frame(visit=cumsum(c(TRUE, a$cell_id[-nrow(a)]!=a$cell_id[-1L])),
      cell_id=as.integer(a$cell_id),species=as.character(a$species_code),age=as.integer(a$age),
      above=as.integer(a$biomass),requested=as.integer(a$biomass),prescription=rep("",nrow(a)))
  })
  n <- 0L
  for(i in seq_along(rows)) if(nrow(rows[[i]])) { rows[[i]]$visit <- rows[[i]]$visit+n; n <- max(rows[[i]]$visit) }
  do.call(rbind,c(list(empty),rows))
}

.basefire_pnet_requests <- function(result) {
  if (!is.null(result$raw_events) && is.null(names(result$raw_events)) &&
      !identical(getOption("landisR.fire.batch_events"), FALSE)) {
    z <- basefire_requests_batch_274(result$raw_events)
    if (!is.null(z)) return(z)
  }
  .basefire_pnet_requests_legacy_274(result)
}
