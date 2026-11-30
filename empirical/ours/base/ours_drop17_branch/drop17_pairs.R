# Pair under the EXISTING 121-column arm mask, THEN drop columns. Never reclean first.
make_ours_drop17_pairs<-function(data,target,h){
 pair<-make_pairs(data,target,h)
 removed<-jsonlite::fromJSON(file.path(base,'DROP17.json'))
 stopifnot(length(pair$dictionary)==121L,length(removed)==17L,all(removed%in%pair$dictionary))
 keep<-which(!pair$dictionary%in%removed)
 pair$x<-pair$x[,keep,drop=FALSE];pair$xp<-pair$xp[keep];pair$dictionary<-pair$dictionary[keep]
 stopifnot(ncol(pair$x)==104L)
 pair
}
