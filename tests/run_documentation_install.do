version 16.0
cd "E:/genmatch-stata"
capture log close _all
log using "tests/documentation_install_results.log", text replace
sysdir set PLUS "E:/genmatch-stata/tests/install_plus"
net install genmatch, from("E:/genmatch-stata") replace
cd "E:/genmatch-stata/tests"
python set exec "C:/Python314/python.exe"
findfile genmatch_tutorial.do
local tutorial "`r(fn)'"
assert strpos("`tutorial'", "install_plus") > 0
findfile genmatch_training.dta
local training_data "`r(fn)'"
assert strpos("`training_data'", "install_plus") > 0
frame create installed_training
frame installed_training: use "`training_data'"
frame installed_training: assert _N == 200
do "`tutorial'"
findfile genmatch_firms.do
local firms "`r(fn)'"
assert strpos("`firms'", "install_plus") > 0
do "`firms'"
findfile genmatch_firms.dta
local firm_data "`r(fn)'"
assert strpos("`firm_data'", "install_plus") > 0
frame create installed_firms
frame installed_firms: use "`firm_data'"
frame installed_firms: assert _N == 180
display "DOCUMENTATION_INSTALL_CHECK_COMPLETE"
log close
exit, clear
