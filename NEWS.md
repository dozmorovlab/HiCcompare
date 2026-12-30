# HiCcompare 1.37.1 (2026-12-29)

* Fix `cooler2bedpe()`, which shifted all interactions by one bin (#14).
  Re-import data that was read with this function.
* `create.hic.table()` and `total_sum()` scale both matrices to a common depth,
  so results no longer depend on the input order (#15, #35). `M` values are the
  same, but `IF1`, `IF2` and `A` change; review manually selected `A.min` cutoffs.
* Correct TPR/FPR in `filter_params()` (#32) and convergence of `KRnorm()` (#27)
  and `SCN()`, stop on multi-chromosome input in `create.hic.table()`, and fix
  duplicated rows in `hic_compare()`, ignored settings in `MA_norm()`, and other
  minor bugs.

# HiCcompare 1.35.2 (2026-09-30)

* Build `GInteractions` input tables from InteractionSet accessors instead of
  coercing S4 objects through `data.table`, restoring compatibility with
  Bioconductor 3.24.

# HiCcompare 1.35.1 (2026-09-16)

* Fix conversion of `GInteractions` inputs, resolving "no method for coercing
  this S4 class to a vector" errors.

# HiCcompare 1.23.1 (2023-06-03)

* Fix cooler2sparse function when a cool file has only a single chromosome. 
Thanks to @junjunlab, @agata-sm, https://github.com/dozmorovlab/HiCcompare/issues/28
* Update cool file handling in the vignette.

# HiCcompare 1.20.1 (2022-11-28)

* Use more secure HTTPS URL for Aiden Lab (PR #12 by @paulmenzel)

# HiCcompare 1.11.1 (2020-08-14)

* Add CITATION, also to README.md file
* Update NEWS
* Update DESCRIPTION
    * Add Mikhail Dozmorov as Maintainer
    * Add URL and BugReports fields
* Revert breaking changes
    * KRnormalization.R, line 75, Z = rk/v; rho_km1 = t(rk) %*% Z;
    * hic_compare.R, line 99, A.min <- ceiling(mean(A_q10))

# HiCcompare 1.11.0 (2020-02-11)

* New method to read in .cool files, cooler2bedpe()
* New method for comparison, hic_compare()
