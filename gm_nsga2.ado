*! gm_nsga2 0.6.1 02jan2027
* Experimental NSGA-II search for trade-offs between balance and retention.
* Not part of the installed package; see NSGA2_EXPERIMENT.md.
program define gm_nsga2, rclass
    version 16.0
    syntax varlist(min=1 numeric) [if] [in], TREATment(varname numeric) ///
        [BALance(varlist numeric) ESTimand(string) M(integer 1) ///
        POPsize(integer 16) GENerations(integer 9) SEED(integer 12345) ///
        MINWeight(real 0) MAXWeight(real 1000) MUTation(real .2) INTEGER ///
        EXACT(varlist numeric) CALiper(numlist min=1 >=0) NOREPlacement NOTies ///
        STARTing(numlist min=1 >=0) DTOLerance(real .00001) ///
        MINRETention(real .8) FRONTier(name)]
    if "`estimand'" == "" local estimand ATT
    local estimand = upper("`estimand'")
    if "`balance'" == "" local balance `varlist'
    if "`frontier'" == "" local frontier gmfront
    local outside : list exact - varlist
    if "`outside'" != "" {
        di as err "exact() variables must also appear in the matching varlist"
        exit 198
    }
    capture frame `frontier': count
    if !_rc {
        di as err "frame `frontier' already exists; choose frontier(newname) or drop it"
        exit 110
    }
    marksample touse
    markout `touse' `treatment' `balance'
    * Settings that gm_options() reads and this search does not vary.
    local objective smd
    local loss lexical
    local optimizer genetic
    local ksmethod auto
    local noks noks
    local nboots 0
    local wait 1
    local tolerance = sqrt(c(epsdouble))
    local descale .8
    local decrossover .7
    tempname wmat
    gm_load
    capture mata: mata describe gm_nsga2()
    if _rc {
        quietly findfile gm_nsga2.mata
        run `"`r(fn)'"'
    }
    local home = c(frame)
    local rng = c(rng)
    local rngstate = c(rngstate)
    quietly set rng mt64
    local mtstate = c(rngstate)
    capture noisily mata: gm_run_nsga2()
    local rc = _rc
    quietly set rngstate `mtstate'
    quietly set rng `rng'
    quietly set rngstate `rngstate'
    if `rc' {
        quietly frame change `home'
        capture frame drop `frontier'
        exit `rc'
    }
    matrix rownames `wmat' = `varlist'
    matrix colnames `wmat' = `varlist'
    di as txt "NSGA-II evaluated " as res `evaluations' as txt " designs; chose design " ///
        as res `choice' as txt " of the trade-offs in frame " as res "`frontier'"
    return matrix weights = `wmat'
    return scalar max_smd = `max_smd'
    return scalar retention = `retention'
    return scalar rms_gap = `rms_gap'
    return scalar N_matched = `matched'
    return scalar evaluations = `evaluations'
    return scalar choice = `choice'
    return local frontier "`frontier'"
end
