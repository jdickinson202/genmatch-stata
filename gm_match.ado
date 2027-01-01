*! gm_match 0.6.0 01jan2027
program define gm_match, rclass
    version 16.0
    // Match with fixed weights; all matching options go to the same engine.
    syntax varlist(min=1 numeric) [if] [in], TREATment(varname numeric) ///
        WEIGHTS(name) [*]
    genmatch `varlist' `if' `in', treatment(`treatment') weights(`weights') `options'
    return add
end
