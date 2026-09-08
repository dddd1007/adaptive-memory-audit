# Read-only checks for statements clarified in the final manuscript.
# Usage: Rscript --vanilla validation/check_review_claims.R STUDY_ROOT OUTPUT.csv
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L)
root <- normalizePath(args[1],mustWork=TRUE)
d <- read.csv(file.path(root,'empirical_workflow/data/analysis_transitions_deidentified.csv'))
checks <- data.frame(check=character(),value=character(),pass=logical())
check <- function(name,value,pass) {
 checks[nrow(checks)+1L,] <<- list(name,as.character(value),isTRUE(pass))
}
sets <- lapply(c(.25,.5,1),function(x) which(d$last_scheduled_interval_days>=x))
check('positive_thresholds_identical',paste(vapply(sets,length,integer(1)),collapse='/'),identical(sets[[1]],sets[[2]])&&identical(sets[[2]],sets[[3]]))
check('plan_subset_transitions',length(sets[[2]]),length(sets[[2]])==1724L)
check('plan_subset_again',sum(d$next_first_ease[sets[[2]]]==1),sum(d$next_first_ease[sets[[2]]]==1)==161L)
short <- sort(unique(d$last_scheduled_interval_days[d$last_scheduled_interval_days>0 & d$last_scheduled_interval_days<1]))*86400
check('subday_intervals_seconds',paste(round(short,6),collapse='/'),length(short)==3L&&max(abs(short-c(60,330,600)))<1e-6)
check('all_transitions',nrow(d),nrow(d)==2045L)
check('all_again',sum(d$next_first_ease==1),sum(d$next_first_ease==1)==199L)
legacy <- readLines(file.path(root,'studies/legacy_certification/vendor/src/run_revision_simulations.jl'))
start <- grep('^function run_observational',legacy)
end <- grep('^function run_oracle_and_context',legacy)
obs <- paste(legacy[start:(end-1L)],collapse='\n')
check('observational_learner_counts','30 in both certified architectures',grepl('simulate_spaced(seed,30,a)',obs,fixed=TRUE)&&grepl('n_people=30',obs,fixed=TRUE))
mrt <- read.csv(file.path(root,'studies/legacy_certification/outputs/mrt_effect_replications_spaced_summary.csv'))
check('randomized_summary_present',nrow(mrt),nrow(mrt)==4L)
write.csv(checks,args[2],row.names=FALSE)
print(checks,row.names=FALSE)
stopifnot(all(checks$pass))
