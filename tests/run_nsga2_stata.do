version 16.0
* Run with the repository root as the working directory.
global GM_ROOT = subinstr(c(pwd), "\", "/", .)
confirm file "$GM_ROOT/genmatch.ado"
capture log close _all
log using "tests/nsga2_stata_results.log", text replace
adopath ++ "$GM_ROOT"
capture confirm file "C:/Python314/python.exe"
if !_rc python set exec "C:/Python314/python.exe"
capture noisily do "examples/nsga2_demo.do"
local nsga_rc = _rc
display "NSGA2_STATA_RETURN_CODE=" `nsga_rc'
log close
exit, clear
