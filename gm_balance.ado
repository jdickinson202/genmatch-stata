*! gm_balance 0.6.0 01jan2027
program define gm_balance, rclass
    version 16.0
    syntax varlist(min=1 numeric), TREATment(varname numeric) ///
        [PAIRS(name) NOKS UNPaired NBOOTS(integer 0) SEED(integer 12345) KSMETHOD(string)]
    if "`pairs'" == "" local pairs gmpairs
    if "`ksmethod'" == "" local ksmethod auto
    frame `pairs': confirm variable treated_obs control_obs anchor_obs pair_weight ///
        distance _gm_source _gm_sample _gm_treat
    tempname gm_bmat
    capture frame `pairs': confirm variable _gm_signature
    if _rc {
        di as err "frame `pairs' was made by an older version or by engine(python); rerun genmatch"
        exit 459
    }
    frame `pairs': local gm_source = _gm_source[1]
    frame `pairs': local gm_signature = _gm_signature[1]
    gm_load
    mata: st_local("gm_current", gm_sign(st_local("gm_source")))
    if "`gm_current'" != "`gm_signature'" {
        di as err "data values, row order, or sample marker changed since matching; rerun genmatch"
        exit 459
    }
    local gm_home = c(frame)
    local gm_rng = c(rng)
    local gm_rngstate = c(rngstate)
    quietly set rng mt64
    local gm_mtstate = c(rngstate)
    capture noisily mata: gm_run_balance()
    local gm_rc = _rc
    quietly set rngstate `gm_mtstate'
    quietly set rng `gm_rng'
    quietly set rngstate `gm_rngstate'
    quietly frame change `gm_home'
    if `gm_rc' exit `gm_rc'
    matrix rownames `gm_bmat' = `varlist'
    matrix colnames `gm_bmat' = mean_t_before mean_c_before smd_before ///
        mean_t_after mean_c_after smd_after variance_ratio paired_t_p ks_d ks_p
    matrix list `gm_bmat', format(%10.4g)
    return matrix balance = `gm_bmat'
    return local pairs "`pairs'"
end
