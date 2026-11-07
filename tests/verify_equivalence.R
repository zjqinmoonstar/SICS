# Run from the repository root:
# Rscript --vanilla tests/verify_equivalence.R /path/to/original/package
argv <- commandArgs(TRUE)
stopifnot(length(argv)>=1L)
original_dir <- normalizePath(argv[1],winslash='/',mustWork=TRUE)
root <- normalizePath(if(length(argv)>=2L) argv[2] else '.',winslash='/',mustWork=TRUE)
stopifnot(requireNamespace('jsonlite',quietly=TRUE),requireNamespace('digest',quietly=TRUE))
Sys.setenv(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
manifest <- jsonlite::fromJSON(file.path(root,'SOURCE_MANIFEST.json'))
for(nm in names(manifest$source_files_sha256)) stopifnot(identical(
  digest::digest(file.path(original_dir,nm),algo='sha256',file=TRUE),manifest$source_files_sha256[[nm]]))
stopifnot(identical(digest::digest(file.path(root,manifest$bundle_file),algo='sha256',file=TRUE),manifest$bundle_sha256))
# Static proof: flattened parsed source expressions, omitting only the explicit
# original path/bootstrap/source loader expressions, match exactly.
vendor <- as.list(parse(file.path(original_dir,'vendor_r06.R'),keep.source=FALSE))
acore <- as.list(parse(file.path(original_dir,'A_core.R'),keep.source=FALSE))
joint <- as.list(parse(file.path(original_dir,'joint_core.R'),keep.source=FALSE))
stopifnot(identical(acore[[1]],quote(args<-commandArgs(TRUE))),
          identical(acore[[2]],quote(base<-args[1])),
          identical(acore[[3]],quote(source(file.path(base,'vendor_r06.R')))),
          identical(joint[[1]],quote(source(file.path(base,'A_core.R')))))
expected <- c(vendor,acore[-(1:3)],joint[-1])
bundled <- as.list(parse(file.path(root,manifest$bundle_file),keep.source=FALSE))
stopifnot(identical(expected,bundled[seq_along(expected)]))
cat('Parsed expression equivalence PASS:',length(expected),'algorithm expressions\n')
work <- file.path(root,'.local_verification');dir.create(work,showWarnings=FALSE)
rscript <- file.path(R.home('bin'),if(.Platform$OS.type=='windows') 'Rscript.exe' else 'Rscript')
for(v in c('original','bundled')) {
  status <- system2(rscript,c('--vanilla',shQuote(file.path(root,'tests','run_variant.R')),
    shQuote(original_dir),v,shQuote(root),shQuote(file.path(work,paste0(v,'.rds')))))
  stopifnot(identical(status,0L))
}
a <- readRDS(file.path(work,'original.rds'));b <- readRDS(file.path(work,'bundled.rds'))
stopifnot(identical(a$functions,b$functions),identical(a$constants,b$constants),
          identical(a$helpers,b$helpers),identical(a$full,b$full),
          identical(a$cache_keys,b$cache_keys))
# Never publish the synthetic result objects; only this compact verification report.
report <- list(passed=TRUE,utc=format(Sys.time(),tz='UTC',usetz=TRUE),R=R.version.string,
  packages=list(jsonlite=as.character(packageVersion('jsonlite')),digest=as.character(packageVersion('digest'))),
  bundle_sha256=manifest$bundle_sha256,source_files_sha256=manifest$source_files_sha256,
  parsed_expressions_identical=TRUE,parsed_expression_count=length(expected),total_expressions_including_driver=length(bundled),
  final_function_definitions_identical=TRUE,function_count=length(a$functions),function_names=names(a$functions),
  constants_and_initial_cache_identical=TRUE,helper_cases_identical=names(a$helpers),
  complete_fit_objects_identical=names(a$full),comparison='R identical(); no numeric tolerance or field exclusion',
  populated_cache_keys_identical=TRUE,original_runtime=a$summaries,bundled_runtime=b$summaries,
  limits=c('Two synthetic end-to-end regressions, not a rerun of all paper simulations',
           'Behavioral equivalence preserves existing statistical choices and limitations',
           'External CRAN dependencies jsonlite and digest remain required',
           'Only path/bootstrap/source loaders removed; function definition order preserved'))
dir.create(file.path(root,'verification'),showWarnings=FALSE)
jsonlite::write_json(report,file.path(root,'verification','EQUIVALENCE_REPORT.json'),pretty=TRUE,auto_unbox=TRUE,digits=17)
cat('All equivalence checks PASS:',length(a$functions),'functions,',length(a$full),'full fits\n')
