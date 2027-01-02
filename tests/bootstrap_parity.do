* Bootstrap KS p-values in Mata against R's GenBalance for the random designs.
* With the same resamples they must be equal; with Stata's own random numbers
* they must agree within simulation error.
version 16.0
gm_load
clear
quietly import delimited using "$GM_ROOT/tests/r_fixtures/bootstrap_ks.csv", asdouble
mata: bootref = st_data(., .)
clear
quietly infile double v using "$GM_ROOT/tests/reference_values/random_designs.txt"
mata:
mata set matastrict on
real matrix take(real colvector v, real scalar at, real scalar r, real scalar c)
{
    real matrix A
    if (r*c == 0) return(J(r, c, .))
    A = rowshape(v[|at+1 \ at+r*c|], r)
    at = at + r*c
    return(A)
}
void bootparity(real matrix boot)
{
    struct gm_problem scalar P
    struct gm_matches scalar M
    real colvector v, z, draw, pool, keep
    real rowvector h, hits, obs, own
    real matrix x, tr, ref, r, B
    real scalar at, i, b, n, state, dd, dp, count, pl, skip

    v = st_data(., "v"); z = J(0, 1, .)
    at = dd = dp = count = 0
    while (at < rows(v)) {
        h = take(v, at, 1, 12)
        x = take(v, at, h[2], h[3]); tr = take(v, at, h[2], 1)
        skip = 2*h[3] + h[7]*h[2] + h[8]*h[3] + 3*h[9]     // settings not needed here
        at = at + skip
        ref = take(v, at, h[10], 3)
        at = at + h[11] + h[12]
        keep = selectindex(boot[.,1] :== h[1])
        if (!rows(keep)) continue
        r = boot[keep, .]
        P = gm_problem()
        P.estimand = "ATT"; P.objective = "pvals"; P.loss = "lexical"; P.optimizer = "genetic"
        P.ksmethod = "auto"; P.m = P.repl = P.ties = P.ks = P.paired = P.memory = P.hard = 1
        P.pop = P.gens = 100; P.wait = 4; P.integer = 0; P.nboots = 200; P.seed = h[1]
        P.tol = 1e-5; P.ntol = sqrt(epsilon(1)); P.mutation = .2; P.descale = .8; P.decross = .7
        P.fitf = P.lossf = NULL
        P.dom = J(h[3], 1, (0,1000))
        P.x = x; P.b = x; P.tr = tr; P.ow = J(h[2], 1, 1)
        gm_setup(P, J(1,0,.), J(1,h[3],0), J(0,3,.))
        M = gm_match_w(P, J(1, h[3], 1))
        M.t = ref[.,1]; M.c = ref[.,2]; M.w = ref[.,3]      // R's pairs, in R's order
        n = rows(ref)
        // the count of each row among treated pairs minus control pairs
        M.net = J(h[2], 1, 0)
        for (i=1; i<=n; i++) {
            M.net[M.t[i]] = M.net[M.t[i]] + 1
            M.net[M.c[i]] = M.net[M.c[i]] - 1
        }
        obs = gm_ksobserved(P, M)
        dd = max((dd, max(abs(obs[r[.,2]']/n - r[.,4]'))))
        pool = M.t \ M.c
        hits = J(1, h[3], 0); state = h[1] + 1
        draw = J(2*n, 1, .)
        for (b=1; b<=100; b++) {
            for (i=1; i<=2*n; i++) {
                state = mod(16807*state, 2147483647)
                draw[i] = floor(state/2147483647*2*n) + 1
            }
            hits = hits + gm_kshits(P, pool[draw], obs)
        }
        dp = max((dp, max(abs(hits[r[.,2]']/100 - r[.,5]'))))
        count = count + rows(r)
        own = gm_ksboot(P, M)
        B = gm_table(P, M)
        if (max(abs(B[r[.,2], 10]' - own[r[.,2]'])) > 0) _error(9, "table does not hold the bootstrap p-values")
        for (i=1; i<=rows(r); i++) {
            pl = (200*own[r[i,2]] + 1000*r[i,6])/1200
            if (pl*(1-pl) > .01) z = z \ (own[r[i,2]] - r[i,6])/sqrt(pl*(1-pl)*(1/200 + 1/1000))
        }
    }
    printf("{txt}%g p-values; largest gaps from R with the same draws: statistic %9.2e, p-value %9.2e\n", count, dd, dp)
    printf("{txt}own draws: %g p-values, mean z %5.2f, sd %5.2f, max |z| %5.2f\n", rows(z), mean(z), sqrt(variance(z)), max(abs(z)))
    if (count != rows(boot)) _error(9, "some reference rows were not checked")
    if (dd > 1e-12 | dp > 1e-12) _error(9, "bootstrap KS differs from R")
    if (rows(z) < 200 | abs(mean(z)) > .25 | abs(sqrt(variance(z))-1) > .2 | max(abs(z)) > 4.5) _error(9, "own draws disagree with R")
}
bootparity(bootref)
mata drop bootparity() take() bootref
end
display as result "Bootstrap KS parity with R passed."
