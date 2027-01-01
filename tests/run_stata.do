version 16.0
* Run with the repository root as the working directory.
global GM_ROOT = subinstr(c(pwd), "\", "/", .)
confirm file "$GM_ROOT/genmatch.ado"
capture log close _all
log using "tests/stata_results.log", text replace
adopath ++ "$GM_ROOT"
capture confirm file "C:/Python314/python.exe"
if !_rc python set exec "C:/Python314/python.exe"
python query
* Default engine first, then the same checks through Python.
capture noisily do "tests/stata_smoke.do"
if !_rc {
    global GM_ENGINE "engine(python)"
    capture noisily do "tests/stata_smoke.do"
}
local smoke_rc = _rc
display "GENMATCH_TEST_RETURN_CODE=" `smoke_rc'
log close
exit, clear
