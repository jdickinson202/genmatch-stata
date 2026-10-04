version 16.0
cd "E:/genmatch-stata"
capture log close _all
log using "tests/stata_results.log", text replace
adopath ++ "E:/genmatch-stata"
python set exec "C:/Python314/python.exe"
python query
capture noisily do "tests/stata_smoke.do"
local smoke_rc = _rc
display "GENMATCH_TEST_RETURN_CODE=" `smoke_rc'
log close
exit, clear
