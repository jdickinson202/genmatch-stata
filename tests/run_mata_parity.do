version 16.0
* Run with the repository root as the working directory. Python only unpacks the fixture.
global GM_ROOT = subinstr(c(pwd), "\", "/", .)
confirm file "$GM_ROOT/genmatch.ado"
capture log close _all
log using "tests/mata_parity_results.log", text replace
adopath ++ "$GM_ROOT"
capture confirm file "C:/Python314/python.exe"
if !_rc python set exec "C:/Python314/python.exe"
timer clear 1
timer on 1
capture noisily do "tests/mata_parity.do"
local parity_rc = _rc
timer off 1
timer list 1
display "MATA_PARITY_RETURN_CODE=" `parity_rc'
log close
exit, clear
