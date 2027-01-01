*! gm_balance 0.4.0 31dec2026
program define gm_balance, rclass
    version 16.0
    syntax varlist(min=1 numeric), TREATment(varname numeric) ///
        [PAIRS(name) NOKS UNPaired NBOOTS(integer 0) SEED(integer 12345) KSMETHOD(string)]
    if "`pairs'" == "" local pairs gmpairs
    frame `pairs': confirm variable treated_obs control_obs anchor_obs pair_weight ///
        distance _gm_source _gm_sha256 _gm_sample _gm_treat
    tempname gm_bmat
    local gm_action balance
    quietly findfile gm_stata.py
    local engine `"`r(fn)'"'
    python script `"`engine'"'
    matrix rownames `gm_bmat' = `varlist'
    matrix colnames `gm_bmat' = mean_t_before mean_c_before smd_before ///
        mean_t_after mean_c_after smd_after variance_ratio paired_t_p ks_d ks_p
    matrix list `gm_bmat', format(%10.4g)
    return matrix balance = `gm_bmat'
    return local pairs "`pairs'"
end
