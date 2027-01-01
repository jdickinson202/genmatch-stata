version 16.0
* Run with the repository root as the working directory; needs Python.
global GM_ROOT = subinstr(c(pwd), "\", "/", .)
confirm file "$GM_ROOT/genmatch.ado"
capture log close _all
log using "tests/cross_engine_results.log", text replace
adopath ++ "$GM_ROOT"
capture confirm file "C:/Python314/python.exe"
if !_rc python set exec "C:/Python314/python.exe"
capture noisily do "tests/cross_engine.do"
local cross_rc = _rc
display "CROSS_ENGINE_RETURN_CODE=" `cross_rc'
log close
exit, clear
