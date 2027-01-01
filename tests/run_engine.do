version 16.0
* Search options, callbacks, cleanup and records, from a folder with only the
* command files.
* Run with the repository root as the working directory.
global GM_ROOT = subinstr(c(pwd), "\", "/", .)
confirm file "$GM_ROOT/genmatch.ado"
capture log close _all
log using "tests/engine_results.log", text replace
local folder = subinstr(c(tmpdir), "\", "/", .) + "/gm_engine_check"
capture mkdir "`folder'"
foreach f in genmatch.ado gm_match.ado gm_balance.ado gm_load.ado gm_engine.mata gm_nsga2.ado gm_nsga2.mata {
    copy "$GM_ROOT/`f'" "`folder'/`f'", replace
}
adopath ++ "`folder'"
quietly cd "`folder'"
local only_rc 0
foreach check in mata_engine search_engine {
    capture noisily do "$GM_ROOT/tests/`check'.do"
    if _rc local only_rc = _rc
}
display "ENGINE_RETURN_CODE=" `only_rc'
log close
exit, clear
