# Complete numerical certification of the original simulation conditions

Original source is retained byte for byte in vendor/src. Certified.jl redirects its
outputs and wraps regression calculations with score and information diagnostics.
All original DGPs, seed loops and replication counts are unchanged. This covers all
adaptivity, context, randomized-effect, null and compliance cells, not just selected
primary datasets. Dynamic likelihoods use three declared fixed starts plus Newton
refinement, a 1e-5 score threshold, positive information, condition < 1e10, the declared
parameter boundaries and Hessian step-size checks. Invalid fits retain their original
replication position; no interval is reported. Conditional and all-attempt coverage
are distinct. The original Wald scale and 1.96 critical value are preserved for these
initial dynamic checks.

The source/configuration freeze is recorded in freeze.json. Regression coefficients,
SEs and dfs were compared against complete original outputs; dynamic estimates were
refitted under the new certification criteria. Base R independently refits four fixed
dynamic datasets. The full df audit compares the original t-quantile expansion against
R's qt. Satterthwaite df itself is not approximated by a fixed cluster count. The df
floor never activated; numerical t-quantile error is reported rather than concealed.

Execution: src/run.jl MODE, for modes observational_spaced, observational_tutor,
context, mrt_spaced, mrt_tutor, dynamic, stress. Then analysis/summarize.jl;
analysis/validate_outputs.R STUDY ORIGINAL_OUTPUT_DIR; src/validate_dynamic.jl and
src/validate_dynamic.R STUDY. src/freeze_check.py check verifies frozen inputs.

The original frozen summary script attempted to parse blank CSV NA fields as numbers.
analysis/summarize.jl corrects only that parser convention; estimation and interval
criteria were not changed. R independently reconstructs summary rows. The corrected
analysis scripts have a separate analysis manifest; the pre-run freeze is preserved.


All 39,000 regression/OLS fits passed certification. Of 1,600 initial dynamic fits,
1,592 passed (seven gradient failures and one Hessian-step failure were retained).
The complete original coefficient/SE/df comparison and independent summary audit
passed 113 checks; four independent R dynamic refits also passed. Across all
realized Satterthwaite dfs (9.1766–98.9999), the df floor never activated and maximum
t-quantile approximation error was .0002365. The 51 independent Pearson/CR2 checks
agreed within 1.44e-11. These results replace partial diagnostics, not the original
simulation design. The 2,000 stress fits retain all attempted-fit denominators.
