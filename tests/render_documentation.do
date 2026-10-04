version 16.0
cd "E:/genmatch-stata"
capture log close _all
log using "tests/documentation_render_results.log", text replace
translate genmatch.sthlp tests/genmatch_help.txt, translator(smcl2txt) replace
translate gm_match.sthlp tests/gm_match_help.txt, translator(smcl2txt) replace
translate gm_balance.sthlp tests/gm_balance_help.txt, translator(smcl2txt) replace
sysdir set PLUS "E:/genmatch-stata/tests/install_plus"
net install genmatch, from("E:/genmatch-stata") replace
display "DOCUMENTATION_RENDER_COMPLETE"
log close
exit, clear
