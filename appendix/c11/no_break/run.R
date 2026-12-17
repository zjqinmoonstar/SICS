argv<-commandArgs(TRUE);stopifnot(length(argv)%in%4:5)
base<-normalizePath(argv[1]);scale0<-as.numeric(argv[2]);seed<-as.integer(argv[3]);coordinate<-if(length(argv)==5L)as.integer(argv[4])else 10L;dest<-argv[length(argv)]
stopifnot(!file.exists(dest),coordinate==10L,scale0%in%c(1,1.25,1.5,2,3))
for(f in c('generate_inputs.R','comparison.R','joint_core.R'))source(file.path(base,f))
d<-draw(seed,scale0,coordinate)
fit<-fit_A(d);a<-r06_path(fit$fit,600L,40L);b<-slasso(d)
out<-lapply(list(Ours=a,SLasso=b),function(f){tr<-d$truth!=0;sel<-f$path!=0;list(SCR=mean(rowSums(tr&sel)/rowSums(tr)),FDP=mean(rowSums(sel&!tr)/pmax(1,rowSums(sel))),full_MSE=mean(rowSums((f$path-d$truth)^2)))})
jsonlite::write_json(list(seed=seed,scale=scale0,coordinate=coordinate,metrics=out),dest,auto_unbox=TRUE,digits=17)
