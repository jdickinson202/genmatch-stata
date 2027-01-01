version 16.0
* The Mata engine must work from an installation that contains no Python files.
* Run with the repository root as the working directory.
global GM_ROOT = subinstr(c(pwd), "\", "/", .)
confirm file "$GM_ROOT/genmatch.ado"
capture log close _all
log using "tests/mata_only_results.log", text replace
local folder = subinstr(c(tmpdir), "\", "/", .) + "/gm_mata_only"
capture mkdir "`folder'"
foreach f in genmatch.ado gm_match.ado gm_balance.ado gm_load.ado gm_engine.mata {
    copy "$GM_ROOT/`f'" "`folder'/`f'", replace
}
adopath ++ "`folder'"
quietly cd "`folder'"
capture findfile gm_stata.py
assert _rc == 601
capture noisily do "$GM_ROOT/tests/mata_engine.do"
local only_rc = _rc
display "MATA_ONLY_RETURN_CODE=" `only_rc'
log close
exit, clear
