# Selector transplanted into a testable function from verified reference joint_core.R lines 32-35.
# original/joint_core_1se_reference.R SHA256 1ff6a8ff97a49f40cf9fab2f205ab430b3576b1e86f3d11b69a797dc0f6fb783.
# Matches manuscript lines 4370-4385. Grid/legality are NOT transplanted from reference.
select_1se <- function(grid,L,Q) {
 stopifnot(ncol(L)==10L,identical(dim(L),dim(Q)),nrow(grid)==nrow(L))
 good<-which(rowSums(is.finite(L))==10L)
 if(!length(good))stop('NO_VALID_JOINT_CANDIDATE')
 if(any(!is.finite(Q[good,,drop=FALSE])))stop('INVALID_FOLD_COMPLEXITY')
 scores<-rowMeans(L);complexity<-rowMeans(Q)
 best<-good[order(scores[good],grid$ah[good],grid$Ch[good],grid$a1[good])[1L]]
 tolerance<-sd(L[best,])/sqrt(10)
 eligible<-good[scores[good]<=scores[best]+tolerance]
 j<-eligible[order(complexity[eligible],scores[eligible],grid$ah[eligible],grid$Ch[eligible],grid$a1[eligible])[1L]]
 list(selected=j,min_loss_index=best,tolerance=tolerance,eligible=eligible,scores=scores,complexity=complexity)
}
