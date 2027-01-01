version 16.0
* Run with the repository root as the working directory.
global GM_ROOT = subinstr(c(pwd), "\", "/", .)
confirm file "$GM_ROOT/genmatch.ado"
capture log close _all
log using "tests/documentation_render_results.log", text replace
translate genmatch.sthlp tests/genmatch_help.txt, translator(smcl2txt) replace
translate gm_match.sthlp tests/gm_match_help.txt, translator(smcl2txt) replace
translate gm_balance.sthlp tests/gm_balance_help.txt, translator(smcl2txt) replace
capture mkdir "tests/install_plus"
sysdir set PLUS "$GM_ROOT/tests/install_plus"
net install genmatch, from("$GM_ROOT") replace
display "DOCUMENTATION_RENDER_COMPLETE"
log close
exit, clear
