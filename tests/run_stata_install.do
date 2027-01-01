version 16.0
* Run with the repository root as the working directory.
global GM_ROOT = subinstr(c(pwd), "\", "/", .)
confirm file "$GM_ROOT/genmatch.ado"
capture log close _all
log using "tests/stata_install_results.log", text replace
capture mkdir "tests/install_plus"
sysdir set PLUS "$GM_ROOT/tests/install_plus"
net install genmatch, from("$GM_ROOT") replace
cd "$GM_ROOT/tests"
findfile genmatch.ado
assert strpos("`r(fn)'", "install_plus")>0
findfile gm_diagnostics.py
assert strpos("`r(fn)'", "install_plus")>0
capture confirm file "C:/Python314/python.exe"
if !_rc python set exec "C:/Python314/python.exe"
capture noisily do "$GM_ROOT/tests/stata_smoke.do"
local smoke_rc = _rc
display "GENMATCH_INSTALL_TEST_RETURN_CODE=" `smoke_rc'
log close
exit, clear
