version 16.0
cd "E:/genmatch-stata"
capture log close _all
log using "tests/nsga2_stata_results.log", text replace
adopath ++ "E:/genmatch-stata"
python set exec "C:/Python314/python.exe"
capture noisily do "examples/nsga2_demo.do"
local nsga_rc = _rc
display "NSGA2_STATA_RETURN_CODE=" `nsga_rc'
log close
exit, clear
