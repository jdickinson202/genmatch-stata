* The Mata engine against R's own matches and scores for 240 random designs.
* Each design runs twice: with cached distances and in small blocks.
version 16.0
gm_load
tempfile stream
python script "$GM_ROOT/tests/stream_random_designs.py", ///
    args("$GM_ROOT/tests/r_fixtures/random_designs.json.gz" "`stream'")
clear
quietly infile double v using "`stream'"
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
void parity()
{
    struct gm_problem scalar P
    struct gm_matches scalar M
    real colvector v, o
    real scalar at, pass, cases, scored, small, j, dm, dt, dks, dka, dq, d
    real rowvector h, w, cal, exact, s, q
    real matrix x, tr, ow, restr, ref, A, B
    string rowvector est, qq

    est = ("ATT","ATC","ATE")
    qq = ("qqmean.mean","qqmean.max","qqmedian.median","qqmedian.max","qqmax.mean","qqmax.max")
    v = st_data(., "v")
    for (pass=1; pass<=2; pass++) {
        at = cases = scored = small = dm = dt = dks = dka = dq = 0
        while (at < rows(v)) {
            h = take(v, at, 1, 12)
            x = take(v, at, h[2], h[3]); tr = take(v, at, h[2], 1)
            exact = take(v, at, 1, h[3]); w = take(v, at, 1, h[3])
            ow = h[7] ? take(v, at, h[2], 1) : J(h[2], 1, 1)
            cal = h[8] ? take(v, at, 1, h[3]) : J(1, 0, .)
            restr = take(v, at, h[9], 3); ref = take(v, at, h[10], 3)
            s = take(v, at, 1, h[11]); q = take(v, at, 1, h[12])
            P = gm_problem()
            P.estimand = est[h[4]+1]; P.objective = "pvals"; P.loss = "lexical"
            P.optimizer = "genetic"; P.ksmethod = "auto"
            P.m = h[5]; P.repl = h[6]; P.ties = P.ks = P.paired = P.memory = P.hard = 1
            P.pop = P.gens = 100; P.wait = 4; P.seed = 12345; P.nboots = P.integer = 0
            P.tol = 1e-5; P.ntol = sqrt(epsilon(1)); P.mutation = .2; P.descale = .8; P.decross = .7
            P.fitf = P.lossf = NULL
            P.dom = J(h[3], 1, (0,1000))
            if (pass == 2) { P.maxcache = 0; P.maxblock = 700; }
            P.x = x; P.b = x; P.tr = tr; P.ow = ow
            gm_setup(P, cal, exact, restr)
            M = gm_match_w(P, w)
            A = M.t, M.c, M.w
            if (rows(A) != rows(ref)) _error(9, sprintf("design %g: %g pairs, R has %g", h[1], rows(A), rows(ref)))
            cases++
            if (rows(A)) {
                o = order((A[.,(1,2)], round(A[.,3],1e-9)), (1,2,3)); A = A[o,.]
                o = order((ref[.,(1,2)], round(ref[.,3],1e-9)), (1,2,3)); ref = ref[o,.]
                d = max(abs(A-ref)); dm = max((dm, d))
                if (d > 1e-9) _error(9, sprintf("design %g: matches differ", h[1]))
            }
            if (!h[11] | M.nanch < 2) continue
            scored++; small = small + (rows(A) < 100)
            B = gm_table(P, M)
            dt = max((dt, abs(B[.,8]' - s[|1 \ h[3]|])))
            for (j=1; j<=h[3]; j++) {
                if (!P.many[j]) continue
                d = abs(B[j,10] - s[h[3]+j])
                if (rows(A) < 100) dks = max((dks, d))
                else dka = max((dka, d))
            }
            // the fast scoring path must equal the sorted table
            o = B[.,8] \ editmissing(B[.,10], 2)
            for (j=1; j<=h[3]; j++) if (!P.many[j]) o[h[3]+j] = B[j,8]
            d = max(abs(sort(o,1)' - gm_fitness(P, M)))
            if (d > 1e-12) _error(9, sprintf("design %g: table and fitness differ", h[1]))
            for (j=1; j<=cols(q); j++) {
                P.objective = qq[j]
                dq = max((dq, abs(-gm_fitness(P, M)[1] - q[j])))
            }
        }
        printf("{txt}pass %g: %g designs, %g scored (%g under 100 pairs)\n", pass, cases, scored, small)
        printf("{txt}largest gaps from R: weights %9.2e, t %9.2e, exact KS %9.2e, asymptotic KS %9.2e, eQQ %9.2e\n",
               dm, dt, dks, dka, dq)
        if (cases < 200 | small <= 80 | scored-small <= 40) _error(9, "fixture no longer covers both KS rules")
        if (dt > 1e-9 | dks > 1e-9 | dka > 5e-5 | dq > 1e-9) _error(9, "scores differ from R")
    }
}
parity()
mata drop parity() take()
end
display as result "Mata parity with R passed."
