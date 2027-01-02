version 16.0
* Run with the repository root as the working directory.
global GM_ROOT = subinstr(c(pwd), "\", "/", .)
confirm file "$GM_ROOT/genmatch.ado"
capture log close _all
log using "tests/parity_results.log", text replace
adopath ++ "$GM_ROOT"
timer clear 1
timer on 1
local parity_rc 0
foreach check in r_parity bootstrap_parity engine_designs search_reference {
    capture noisily do "tests/`check'.do"
    if _rc local parity_rc = _rc
}
timer off 1
timer list 1
display "PARITY_RETURN_CODE=" `parity_rc'
log close
exit, clear
