# Upstream reference source

`Matching/` is the complete, unmodified CRAN Matching 4.10-15 source release.
The original archive is `Matching_4.10-15.tar.gz`, retrieved on 2026-10-04 from
<https://cran.mirror.garr.it/CRAN/src/contrib/Matching_4.10-15.tar.gz>.
SHA-256 hashes of the archive and every extracted file are in `MANIFEST.json`.
The original package `MD5`, copyright notices, author credits, and licensing
metadata are retained. Upstream is licensed GPL-3; the Stata port is
GPL-3.0-only, with attribution preserved.

The requested port scope is **GenMatch**, the function defined in
`Matching/R/GenMatching.R`, with its fitness helpers in
`Matching/R/GenBalance.R` and matching kernels in `Matching/src/matching.cc`.
The whole archive is retained to make references and dependencies auditable;
it does not expand the requested scope to the full Matching package.

These files are reference material and are not installed by `genmatch.pkg`.
Stata and Python never load R at runtime. Installed R Matching 4.10-15 was
used to execute the deterministic fixtures in `tests/r_fixtures/`.
