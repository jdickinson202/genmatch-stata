version 16.0
cd "E:/genmatch-stata"
capture log close _all
log using "tests/stata_install_results.log", text replace
capture mkdir "tests/install_plus"
sysdir set PLUS "E:/genmatch-stata/tests/install_plus"
net install genmatch, from("E:/genmatch-stata") replace
cd "E:/genmatch-stata/tests"
findfile genmatch.ado
assert strpos("`r(fn)'", "install_plus")>0
findfile gm_diagnostics.py
assert strpos("`r(fn)'", "install_plus")>0
python set exec "C:/Python314/python.exe"
capture noisily do "E:/genmatch-stata/tests/stata_smoke.do"
local smoke_rc = _rc
display "GENMATCH_INSTALL_TEST_RETURN_CODE=" `smoke_rc'
log close
exit, clear
