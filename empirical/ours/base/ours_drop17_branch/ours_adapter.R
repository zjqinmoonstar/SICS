# Load with base pointing at this isolated ours_branch; calendar_core.R must be loaded first.
source(file.path(base,'joint_core.R'))
latest_regime <- function(pair,breaks) {
 n<-length(pair$y);bp<-sort(unique(as.integer(breaks)))
 stopifnot(all(bp>=2L & bp<=n),length(pair$y_month)==n)
 first<-if(length(bp))max(bp)else 1L
 span<-pair$train_response_cutoff_month-pair$y_month[first]+1L
 list(first=first,rows=seq.int(first,n),months=span,feasible=span>=40L,
      first_response=pair$y_dates[first],last_response=tail(pair$y_dates,1))
}
