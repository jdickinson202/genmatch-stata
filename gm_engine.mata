*! gm_engine.mata 0.6.1 02jan2027
* Mata engine for genmatch-stata: matching, balance, and weight search.
* Copyright (C) 2026-2027 genmatch-stata contributors. GPL-3.0-only.
*
* Loaded on demand by genmatch.ado and gm_balance.ado (see gm_load.ado).
* Follows R Matching 4.10-15.
*
* Conventions
*   Missing (.) marks a forbidden pair in a distance matrix.
*   Direction 1 has treated focal units, direction 2 has control focal units.
*   Mata's order() does not promise stable ties, so a row number is always
*   added as the last sort key.
version 16.0
mata:
mata set matastrict on

struct gm_problem {
    // data
    real matrix    x, z, b
    real colvector tr, ow, prio
    real scalar    n, k, nb, unitw, nanchors
    real scalar    maxcache, maxblock   // cells; missing = default
    // options
    string scalar  estimand, objective, loss, optimizer, ksmethod
    real scalar    m, repl, ties, tol, ntol, ks, paired, nboots, seed
    real scalar    pop, gens, wait, mutation, integer, memory, hard, descale, decross
    real scalar    gpfeatures, gpdepth, gppenalty, gpmax    // optimizer(gp) only
    real rowvector cal
    real matrix    dom
    pointer(function) scalar fitf, lossf
    // direction-specific: focal rows, candidate rows, cached distance parts
    pointer(real colvector) rowvector foc, can
    pointer(real matrix)    rowvector sq, fixed
    pointer(real colvector) rowvector forb
    // balance columns: sort order, last position of each run of equal values
    pointer(real colvector) rowvector ord, last
    real rowvector many, mt0, mc0, scale
}

struct gm_matches {
    real colvector anchor, other, t, c, w, d
    real colvector net      // signed row count: +treated uses, -control uses
    real scalar    nanch
}

struct gm_result {
    struct gm_matches scalar mt
    real rowvector w, fit
    real matrix    bal, hist
    real scalar    gen, evals, converged
    string colvector pops   // JSON records, only when requested
    string rowvector trees  // optimizer(gp): features, their values, penalized score
    real matrix    features
    real rowvector selection
}

real scalar gm_engine_version() return(601)

void gm_fail(string scalar msg)
{
    errprintf("%s\n", msg)
    exit(198)
}

// ---------------------------------------------------------------- setup

void gm_validate(struct gm_problem scalar P)
{
    string rowvector qq

    qq = ("qqmean.mean", "qqmean.max", "qqmedian.median", "qqmedian.mean",
          "qqmedian.max", "qqmax.mean", "qqmax.max")
    if (!anyof(("ATT","ATC","ATE"), P.estimand)) gm_fail("estimand must be ATT, ATC, or ATE")
    if (!anyof((qq, "pvals", "smd", "custom"), P.objective) |
        !anyof(("lexical","max","custom"), P.loss)) gm_fail("invalid objective or loss")
    if (!anyof(("genetic","de","random","gp"), P.optimizer)) gm_fail("optimizer must be genetic, de, random, or gp")
    if (!anyof(("auto","asymptotic","exact"), P.ksmethod)) gm_fail("ksmethod must be asymptotic, auto, or exact")
    if (P.m < 1)     gm_fail("m must be a positive integer")
    if (P.pop < 4)   gm_fail("population must be at least 4")
    if (P.gens < 1 | P.wait < 1) gm_fail("generations and wait must be positive integers")
    if (P.seed < 0 | P.seed > 2147483647) gm_fail("seed must be between 0 and 2147483647")
    if (P.nboots < 0) gm_fail("nboots must be a nonnegative integer")
    if (P.loss == "custom" & P.objective != "pvals") gm_fail("custom loss applies only to the pvals objective")
    if (P.objective == "custom" & P.fitf == NULL) gm_fail("objective(custom) requires fitfunction()")
    if (P.loss == "custom" & P.lossf == NULL) gm_fail("loss(custom) requires lossfunction()")
    if (!(P.descale > 0 & P.descale < 2)) gm_fail("descale must be between zero and two")
    if (!(P.decross >= 0 & P.decross <= 1)) gm_fail("decrossover must be between zero and one")
    if (!(P.mutation >= 0 & P.mutation <= 1)) gm_fail("mutation must be between zero and one")
    if (!(P.tol >= 0 & P.tol < .) | !(P.ntol > 0 & P.ntol < .)) gm_fail("tolerances must be nonnegative/positive respectively")
    if (P.optimizer == "gp") {
        if (!anyof(1..10, P.gpfeatures)) gm_fail("gpfeatures must be an integer from 1 to 10")
        if (!anyof(1..6, P.gpdepth))     gm_fail("gpdepth must be an integer from 1 to 6")
        if (!(P.gppenalty >= 0 & P.gppenalty < .)) gm_fail("gppenalty must be finite and nonnegative")
    }
}

// Precompute everything that does not depend on the candidate weights.
// cal: K multiples of a standard deviation, or J(1,0,.) for none.
// restr: rows (i, j, distance) in sample row numbers; negative forbids the pair.
void gm_setup(struct gm_problem scalar P, real rowvector cal,
              real rowvector exact, real matrix restr)
{
    real colvector pos, dv
    real rowvector mu, va
    real matrix    R
    real scalar    j, v, i, a, c, maxm, cells

    gm_validate(P)
    P.n = rows(P.x); P.k = cols(P.x); P.nb = cols(P.b)
    if (hasmissing(P.x) | hasmissing(P.b)) gm_fail("covariates must be nonmissing")
    if (any(P.tr :!= 0 :& P.tr :!= 1)) gm_fail("treatment must contain only zero and one")
    if (sum(P.tr) < 2 | sum(!P.tr) < 2) gm_fail("at least two observations in each treatment group are required")
    if (hasmissing(P.ow) | any(P.ow :<= 0)) gm_fail("observation weights must be finite and positive")
    P.unitw = all(P.ow :== 1)

    mu = mean(P.x, P.ow)
    va = mean((P.x :- mu):^2, P.ow) :* (P.n/(P.n-1))
    // Relative test: a small unit of measurement is not a constant column.
    if (any(sqrt(va) :<= 1e-12 :* colmax(abs(P.x)))) {
        gm_fail("matching covariates must have positive variance; remove constant columns")
    }
    P.z = (P.x :- mu) :/ sqrt(va)

    P.cal = J(1, P.k, .)
    if (cols(cal)) {
        if (cols(cal) != 1 & cols(cal) != P.k) gm_fail("caliper must be a nonnegative scalar or length-K vector")
        // Upstream's enforced caliper: weighted mean, but an unweighted sum of
        // squared deviations divided by the sum of the weights.
        P.cal = cal :* sqrt(colsum((P.x :- mu):^2) :/ sum(P.ow))
    }
    for (j=1; j<=P.k; j++) if (exact[j]) P.cal[j] = P.tol

    if (P.estimand == "ATT")      maxm = sum(P.ow :* !P.tr)
    else if (P.estimand == "ATC") maxm = sum(P.ow :* P.tr)
    else                          maxm = min((sum(P.ow :* P.tr), sum(P.ow :* !P.tr)))
    if (P.m > maxm) gm_fail("m exceeds the available comparison group size")

    if (rows(P.dom) != P.k | cols(P.dom) != 2) gm_fail("domains() must have one row per covariate and two columns")
    if (hasmissing(P.dom) | any(P.dom :< 0) | any(P.dom[.,1] :> P.dom[.,2]) | max(P.dom[.,2]) <= 0) {
        gm_fail("domains must satisfy 0 <= lower <= upper, with a positive upper bound")
    }
    if (P.integer & any(ceil(P.dom[.,1]) :> floor(P.dom[.,2]))) gm_fail("each integer domain must contain an integer")

    // Fixed seeded priorities: random ties are the same for every candidate.
    rseed(P.seed)
    P.prio = runiform(P.n, 1)

    P.foc = P.can = J(1, 2, NULL)
    P.forb = J(1, 2, NULL)
    P.sq = P.fixed = J(1, 2, NULL)
    P.nanchors = 0
    for (v=1; v<=2; v++) {
        if (P.estimand == "ATT" & v == 2) continue
        if (P.estimand == "ATC" & v == 1) continue
        P.foc[v] = &(selectindex(P.tr :== (v==1)))
        P.can[v] = &(selectindex(P.tr :== (v==2)))
        P.nanchors = P.nanchors + rows(*P.foc[v])

        // restrictions as (focal position, candidate position, distance)
        pos = J(P.n, 1, 0)
        pos[*P.foc[v]] = 1::rows(*P.foc[v])
        pos[*P.can[v]] = 1::rows(*P.can[v])
        R = J(0, 3, .)
        for (i=1; i<=rows(restr); i++) {
            a = restr[i,1]; c = restr[i,2]
            if (P.tr[a] == P.tr[c]) continue
            if (P.tr[a] != (v==1)) { a = restr[i,2]; c = restr[i,1]; }
            R = R \ (pos[a], pos[c], (restr[i,3] < 0 ? . : restr[i,3]))
        }
        P.fixed[v] = &(R*1)

        // Keep the squared standardized gaps in memory (up to 100 MB) so that
        // one matrix product gives all distances for a candidate.
        cells = rows(*P.foc[v]) * rows(*P.can[v])
        if (cells * P.k <= (P.maxcache < . ? P.maxcache : 12500000)) {
            R = J(cells, P.k, .)
            for (j=1; j<=P.k; j++) {
                dv = rowshape(gm_gap(P.z[*P.foc[v], j], P.z[*P.can[v], j]), cells)
                R[., j] = dv :* dv
            }
            P.sq[v] = &(R*1)
            P.forb[v] = &(rowshape(gm_forbidden(P, v, 1, rows(*P.foc[v])), cells))
        }
    }

    gm_columns(P)
}

// Sort order and runs of equal values for each balance column.
void gm_columns(struct gm_problem scalar P)
{
    real scalar    j
    real colvector sv, pos

    P.ord = P.last = J(1, P.nb, NULL)
    P.many = J(1, P.nb, 0)
    for (j=1; j<=P.nb; j++) {
        pos  = order((P.b[.,j], (1::P.n)), (1,2))
        sv   = P.b[pos, j]
        P.ord[j]  = &(pos*1)
        P.last[j] = &(selectindex((sv[|1 \ P.n-1|] :!= sv[|2 \ P.n|]) \ 1))
        P.many[j] = rows(*P.last[j]) > 2
    }
    gm_before(P)
}

// All focal-by-candidate gaps f[i] - c[j].
real matrix gm_gap(real colvector f, real colvector c)
    return(f :- J(rows(f), 1, c'))

// 0 if the calipers allow the pair, missing if not.
real matrix gm_forbidden(struct gm_problem scalar P, real scalar v, real scalar lo, real scalar hi)
{
    real scalar    j
    real colvector f
    real matrix    F

    f = (*P.foc[v])[|lo \ hi|]
    F = J(rows(f), rows(*P.can[v]), 0)
    for (j=1; j<=P.k; j++) {
        if (P.cal[j] < .) F = F :+ (abs(gm_gap(P.x[f,j], P.x[*P.can[v],j])) :> P.cal[j])
    }
    return(F :/ (F :== 0))      // 0/1 = 0, positive/0 = missing
}

// Pre-match means and the pooled SD that scales every SMD.
void gm_before(struct gm_problem scalar P)
{
    real colvector w1, w0
    real rowvector v1, v0

    w1 = P.ow :* P.tr
    w0 = P.ow :* !P.tr
    P.mt0 = (w1'P.b) :/ sum(w1)
    P.mc0 = (w0'P.b) :/ sum(w0)
    v1 = (w1'((P.b :- P.mt0):^2)) :/ max((sum(w1)-1, P.ntol))
    v0 = (w0'((P.b :- P.mc0):^2)) :/ max((sum(w0)-1, P.ntol))
    P.scale = sqrt((v1 + v0) :/ 2)
}

// ------------------------------------------------------------- matching

// Squared distances for focal positions lo..hi; missing = forbidden.
real matrix gm_dist(struct gm_problem scalar P, real scalar v, real rowvector w,
                    real scalar lo, real scalar hi)
{
    real matrix    D
    real colvector f
    real scalar    j, r, i

    if (P.sq[v] != NULL) D = rowshape(*P.sq[v] * w' + *P.forb[v], rows(*P.foc[v]))
    else {
        f = (*P.foc[v])[|lo \ hi|]
        D = J(rows(f), rows(*P.can[v]), 0)
        for (j=1; j<=P.k; j++) {
            if (w[j]) D = D + w[j] :* gm_gap(P.z[f,j], P.z[*P.can[v],j]):^2
        }
        D = D + gm_forbidden(P, v, lo, hi)
    }
    // A restriction replaces the distance but cannot override a caliper.
    for (r=1; r<=rows(*P.fixed[v]); r++) {
        i = (*P.fixed[v])[r,1]
        if (i < lo | i > hi) continue
        j = (*P.fixed[v])[r,2]
        if (gm_allowed(P, v, i, j)) D[i-lo+1, j] = (*P.fixed[v])[r,3]
    }
    return(D)
}

real scalar gm_allowed(struct gm_problem scalar P, real scalar v, real scalar i, real scalar j)
{
    return(!any((abs(P.x[(*P.foc[v])[i],.] - P.x[(*P.can[v])[j],.]) :> P.cal)))
}

// Distance of the neighbor at which the cumulated mass first reaches M.
real colvector gm_cutoffs(struct gm_problem scalar P, real matrix D, real colvector mass)
{
    real scalar    r, s
    real colvector cut, i, cum
    real matrix    w

    if (P.unitw & P.m == 1) return(rowmin(D))
    cut = J(rows(D), 1, .)
    for (r=1; r<=rows(D); r++) {
        if (P.unitw) {
            minindex(D[r,.], P.m, i, w)
            if (length(i) >= P.m) cut[r] = D[r, i[P.m]]
        }
        else {
            i   = order((D[r,.]', (1::cols(D))), (1,2))
            cum = runningsum(mass[i] :* (D[r,i]' :< .))
            if (cum[rows(cum)] < P.m) continue
            s = selectindex(cum :>= P.m)[1]
            cut[r] = D[r, i[s]]
        }
    }
    return(cut)
}

// Random-tie or no-replacement choice for one focal unit. Keeps all strictly
// nearer neighbors and fills only the boundary by the fixed priorities.
real colvector gm_choose(struct gm_problem scalar P, real rowvector d,
                         real colvector can, real colvector mass)
{
    real scalar    cut, need
    real colvector i, cum, near, edge

    if (P.unitw & P.m == 1) {
        cut = min(d)
        if (cut >= .) return(J(0,1,.))
        edge = selectindex(d :<= cut + P.tol)'
        if (rows(edge) == 1) return(edge)
        return(edge[order((P.prio[can[edge]], edge), (1,2))[1]])
    }
    i   = order((d', (1::cols(d))), (1,2))
    cum = runningsum(mass[i] :* (d[i]' :< .))
    if (cum[rows(cum)] < P.m) return(J(0,1,.))
    cut  = d[i[selectindex(cum :>= P.m)[1]]]
    near = selectindex(d :< cut - P.tol)'
    edge = selectindex((d :>= cut - P.tol) :& (d :<= cut + P.tol))'
    edge = edge[order((P.prio[can[edge]], edge), (1,2))]
    need = P.m - (rows(near) ? sum(mass[near]) : 0)
    if (need <= 0) return(near)
    i = selectindex(runningsum(mass[edge]) :>= need)
    return(near \ (rows(i) ? edge[|1 \ i[1]|] : edge))
}

struct gm_matches scalar gm_match_w(struct gm_problem scalar P, real rowvector weights)
{
    struct gm_matches scalar M
    real scalar    v, lo, hi, step, nf, nc, r, vec
    real rowvector w, p, avail
    real colvector f, can, mass, tot, ri, ci, pick, cnt
    real matrix    D, S

    if (cols(weights) != P.k | hasmissing(weights)) gm_fail("weights must be a finite length-K vector")
    if (any(weights :< 0) | !any(weights :> 0)) gm_fail("weights must be nonnegative, with a positive entry")
    // R GenMatch's ridge: lift every weight if the smallest is (almost) zero.
    w = gm_ridge(P, weights)
    M.anchor = M.other = M.w = M.d = J(0, 1, .)
    M.net = J(P.n, 1, 0)
    M.nanch = 0
    vec = P.repl & P.ties
    for (v=1; v<=2; v++) {
        if (P.foc[v] == NULL) continue
        can = *P.can[v]; nc = rows(can); nf = rows(*P.foc[v])
        mass = P.ow[can]
        // The two ATE directions draw from disjoint pools, so no-replacement
        // use in one direction cannot affect the other.
        avail = J(1, nc, 0)
        step = P.sq[v] != NULL ? nf : max((1, floor((P.maxblock < . ? P.maxblock : 2000000)/nc)))
        for (lo=1; lo<=nf; lo=lo+step) {
            hi = min((nf, lo+step-1))
            f  = (*P.foc[v])[|lo \ hi|]
            D  = gm_dist(P, v, w, lo, hi)
            if (vec) S = D :<= editmissing(gm_cutoffs(P, D, mass) :+ P.tol, -1)
            else {
                S = J(rows(f), nc, 0)
                for (r=1; r<=rows(f); r++) {
                    pick = gm_choose(P, D[r,.] + avail, can, mass)
                    if (!rows(pick)) continue
                    S[r, pick'] = J(1, rows(pick), 1)
                    if (!P.repl) avail[pick'] = J(1, rows(pick), .)
                }
            }
            cnt = rowsum(S)
            tot = P.unitw ? cnt : S*mass
            p = selectindex(rowshape(S, 1))
            if (!cols(p)) continue
            ri = (floor((p :- 1) :/ nc) :+ 1)'
            ci = p' - (ri :- 1) :* nc
            // [ri,1], not [ri]: a one-row block would otherwise return a row vector
            M.anchor = M.anchor \ f[ri,1]
            M.other  = M.other  \ can[ci,1]
            M.w = M.w \ (P.ow[f[ri,1]] :* mass[ci,1] :/ tot[ri,1])
            M.d = M.d \ rowshape(D, 1)[1,p]'
            M.nanch  = M.nanch + sum(cnt :> 0)
            M.net[f] = M.net[f] + (v==1 ? cnt : -cnt)
            M.net[can] = M.net[can] + (v==1 ? -colsum(S)' : colsum(S)')
        }
    }
    M.t = M.anchor; M.c = M.other
    if (P.estimand != "ATT" & rows(M.anchor)) {
        ri = P.tr[M.anchor]
        M.t = ri :* M.anchor + !ri :* M.other
        M.c = ri :* M.other  + !ri :* M.anchor
    }
    return(M)
}

real rowvector gm_ridge(struct gm_problem scalar P, real rowvector w)
    return(min(w) < P.ntol ? w :+ P.ntol : w)

// Report pairs in data order of the focal units.
void gm_sort_pairs(struct gm_matches scalar M)
{
    real colvector o

    if (!rows(M.anchor)) return
    o = order((M.anchor, (1::rows(M.anchor))), (1,2))
    M.anchor = M.anchor[o]; M.other = M.other[o]; M.t = M.t[o]; M.c = M.c[o]
    M.w = M.w[o]; M.d = M.d[o]
}

// -------------------------------------------------------------- balance

// Matching's Mt.test.pvalue / Mt.test.unpaired.pvalue, one value per column.
// The paired formula keeps R's population variance over the sum of weights.
real rowvector gm_tpvalues(real matrix T, real matrix C, real colvector w, real scalar paired)
{
    real scalar    n, j
    real rowvector mean, a, c, se2, df, p
    real matrix    D

    n = sum(w)
    if (n <= 1) return(J(1, cols(T), 0))    // too little information is never rewarded
    if (paired) {
        D    = T - C
        mean = (w'D) :/ n
        se2  = (w'((D :- mean):^2)) :/ n :/ n
        df   = J(1, cols(T), n-1)
    }
    else {
        mean = (w'T) :/ n
        a    = (w'((T :- mean):^2)) :/ n :/ (n-1)
        se2  = (w'C) :/ n
        c    = (w'((C :- se2):^2)) :/ n :/ (n-1)
        mean = mean - se2
        se2  = a + c
        df   = editmissing(se2:^2 :/ ((a:^2 + c:^2) :/ (n-1)), n-1)
    }
    p = J(1, cols(T), .)
    for (j=1; j<=cols(T); j++) {
        if (se2[j] <= 0) p[j] = mean[j] == 0
        else p[j] = 2*ttail(df[j], abs(mean[j])/sqrt(se2[j]))
    }
    return(p)
}

// Differences between the two empirical CDFs (times the number of pairs) at
// each distinct matched value; `at' returns the pooled count up to that value.
real colvector gm_cdfgap(struct gm_problem scalar P, real colvector net, real scalar j,
                         real colvector at)
{
    real colvector s, g, keep

    s  = net[*P.ord[j]]
    g  = runningsum(s)[*P.last[j]]
    at = runningsum(abs(s))[*P.last[j]]
    keep = selectindex(at :> (0 \ at[|1 \ rows(at)-1|]))
    at = at[keep]
    return(abs(g[keep]))
}

// P(max CDF gap >= K/n) for two samples of n, conditional on pooled ties.
// Same distribution as R's ks.test(exact=TRUE). Each labelling of the pooled
// sample is a walk; only the positions in `at' (ends of tied runs) can attain
// the statistic. v holds the surviving mass for counts lo, lo+1, ...
real scalar gm_ksexact(real scalar K, real scalar n, real colvector at)
{
    real rowvector v
    real scalar    lo, s, i, a, b, r

    if (K <= 0) return(1)
    v = 1; lo = 0; s = 0
    for (i=1; i<=rows(at); i++) {
        for (r=at[i]-s; r>0; r--) v = ((v,0) + (0,v)) :* .5
        s = at[i]
        // keep counts c with |2c - s| < K
        a = max((lo, floor((s-K)/2)+1))
        b = min((lo+cols(v)-1, ceil((s+K)/2)-1))
        if (a > b) return(1)
        v  = v[|a-lo+1 \ b-lo+1|]
        lo = a
    }
    if (n < lo | n > lo+cols(v)-1) return(1)
    return(min((1, max((0, 1 - v[n-lo+1]/binomialp(2*n, n, .5))))))
}

// Limiting Kolmogorov upper tail.
real scalar gm_ksasymp(real scalar z)
{
    real colvector i

    if (z <= 0) return(1)
    i = 1::20
    if (z < 1) return(max((0, 1 - sqrt(2*pi())/z * sum(exp(-((2:*i :- 1):*pi()):^2 :/ (8*z^2))))))
    return(2*sum((-1):^(i:-1) :* exp(-2:*i:^2:*z^2)))
}

// KS statistic and p-value for column j. Both samples have one row per pair.
real rowvector gm_ks(struct gm_problem scalar P, real colvector net, real scalar n, real scalar j)
{
    real colvector at
    real scalar    K

    K = max(gm_cdfgap(P, net, j, at))
    if (P.ksmethod == "exact" | (P.ksmethod == "auto" & n*n < 10000)) return((K/n, gm_ksexact(K, n, at)))
    return((K/n, gm_ksasymp(sqrt(n/2)*K/n)))
}

// Pooled-null bootstrap. Draws are shared across columns and restart from the
// same seed for each candidate, so candidates are compared on equal terms.
real rowvector gm_ksboot(struct gm_problem scalar P, struct gm_matches scalar M)
{
    string scalar  state
    real scalar    i, n
    real rowvector obs, hits
    real colvector pool

    n = rows(M.t)
    pool = M.t \ M.c
    obs = gm_ksobserved(P, M)
    hits = J(1, P.nb, 0)
    state = rngstate()
    rseed(P.seed)
    for (i=1; i<=P.nboots; i++) hits = hits + gm_kshits(P, pool[runiformint(2*n, 1, 1, 2*n)], obs)
    rngstate(state)
    return(hits :/ P.nboots)
}

// Observed KS statistics, times the number of pairs.
real rowvector gm_ksobserved(struct gm_problem scalar P, struct gm_matches scalar M)
{
    real rowvector obs
    real colvector at
    real scalar    j

    obs = J(1, P.nb, 0)
    for (j=1; j<=P.nb; j++) if (P.many[j]) obs[j] = max(gm_cdfgap(P, M.net, j, at))
    return(obs)
}

// Does one resample (data rows; first half treated) reach each observed statistic?
real rowvector gm_kshits(struct gm_problem scalar P, real colvector draw, real rowvector obs)
{
    real rowvector hits
    real colvector sign, v, o, g
    real scalar    j, n

    n = rows(draw)/2
    sign = J(n,1,1) \ J(n,1,-1)
    hits = J(1, P.nb, 0)
    for (j=1; j<=P.nb; j++) {
        if (!P.many[j]) continue
        v = P.b[draw, j]
        o = order((v, (1::2*n)), (1,2))
        v = v[o]
        g = abs(runningsum(sign[o]))
        hits[j] = max(g :* ((v[|1 \ 2*n-1|] :!= v[|2 \ 2*n|]) \ 1)) >= obs[j]
    }
    return(hits)
}

// Standardized difference; an impossible scale gives +/-maxdouble().
real rowvector gm_smd(real rowvector diff, real rowvector scale)
{
    real scalar    j
    real rowvector s

    s = diff :/ scale
    for (j=1; j<=cols(s); j++) {
        if (scale[j] <= 0) s[j] = diff[j] == 0 ? 0 : sign(diff[j])*maxdouble()
    }
    return(s)
}

// Ten columns, in the order documented in genmatch.sthlp.
real matrix gm_table(struct gm_problem scalar P, struct gm_matches scalar M)
{
    real matrix    T, C, B
    real rowvector mt, mc, vt, vc, r
    real scalar    j, n

    T = P.b[M.t, .]; C = P.b[M.c, .]
    n = sum(M.w)
    mt = (M.w'T) :/ n;  mc = (M.w'C) :/ n
    vt = (M.w'((T :- mt):^2)) :/ n
    vc = (M.w'((C :- mc):^2)) :/ n
    r  = vt :/ vc
    for (j=1; j<=P.nb; j++) if (vc[j] <= 0) r[j] = vt[j] == 0 ? 1 : .
    B = P.mt0 \ P.mc0 \ gm_smd(P.mt0-P.mc0, P.scale) \ mt \ mc \ gm_smd(mt-mc, P.scale) \
        r \ gm_tpvalues(T, C, M.w, P.paired) \ J(2, P.nb, .)
    B = B'
    if (P.ks) {
        for (j=1; j<=P.nb; j++) if (P.many[j]) B[j, (9,10)] = gm_ks(P, M.net, rows(M.t), j)
        if (P.nboots > 9) {
            r = gm_ksboot(P, M)
            for (j=1; j<=P.nb; j++) if (P.many[j]) B[j,10] = r[j]
        }
    }
    _editvalue(B,  maxdouble(), .)
    _editvalue(B, -maxdouble(), .)
    return(B)
}

// ------------------------------------------------------------- fitness

real scalar gm_median(real colvector v)
{
    real colvector s
    real scalar    n

    s = sort(v, 1); n = rows(s)
    return((s[floor((n+1)/2)] + s[ceil((n+1)/2)])/2)
}

// Larger is better. Computes only what the objective needs.
real rowvector gm_fitness(struct gm_problem scalar P, struct gm_matches scalar M)
{
    real rowvector f, p, e
    real colvector g, at
    real scalar    j, n, dot
    string scalar  stat, agg

    n = rows(M.t)
    if (P.objective == "custom") {
        // A custom fitness is minimized, as in GenMatch.
        f = -rowshape((*P.fitf)((M.t, M.c, M.w), P.b), 1)
    }
    else if (P.objective == "smd") {
        f = (M.w'P.b[M.t,.] - M.w'P.b[M.c,.]) :/ sum(M.w)
        f = -sort(abs(gm_smd(f, P.scale))', -1)'
    }
    else if (P.objective == "pvals") {
        p = gm_tpvalues(P.b[M.t,.], P.b[M.c,.], M.w, P.paired)
        if (P.ks) {
            // R repeats the t-test value for columns with at most two values.
            e = p
            if (P.nboots > 9) {
                f = gm_ksboot(P, M)
                for (j=1; j<=P.nb; j++) if (P.many[j]) e[j] = f[j]
            }
            else for (j=1; j<=P.nb; j++) if (P.many[j]) e[j] = gm_ks(P, M.net, n, j)[2]
            p = p, e
        }
        f = P.loss == "custom" ? rowshape((*P.lossf)(p), 1) : sort(p', 1)'
    }
    else {
        dot = strpos(P.objective, ".")
        stat = substr(P.objective, 1, dot-1)
        agg  = substr(P.objective, dot+1, .)
        p = J(1, P.nb, .)
        for (j=1; j<=P.nb; j++) {
            g = gm_cdfgap(P, M.net, j, at) :/ n
            p[j] = stat == "qqmean" ? mean(g) : (stat == "qqmedian" ? gm_median(g) : max(g))
        }
        if (agg == "max") f = -sort(p', -1)'
        else f = stat == "qqmedian" ? -gm_median(p') : -mean(p')    // qqmedian.mean is a manual typo for .median
    }
    if (!cols(f) | hasmissing(f)) gm_fail("fitness must return a nonempty finite scalar or vector")
    if (P.loss == "max" & anyof(("pvals","smd"), P.objective)) return(f[1])
    return(f)
}

// -------------------------------------------------------------- search

// Score = (coverage, fitness...); fewer than two matched focal units = -1.
real rowvector gm_score(struct gm_problem scalar P, real rowvector w)
{
    struct gm_matches scalar M

    M = gm_match_w(P, w)
    if (M.nanch < 2) return(-1)
    return(((P.repl ? 0 : M.nanch), gm_fitness(P, M)))
}

real scalar gm_better(real rowvector a, real rowvector b)
{
    real scalar i

    for (i=1; i<=cols(a); i++) {
        if (a[i] > b[i]) return(1)
        if (a[i] < b[i]) return(0)
    }
    return(0)
}

// Score each row of W; repeated weights are scored once when memory is on.
real matrix gm_score_all(struct gm_problem scalar P, real matrix W, transmorphic A,
                         real scalar evals, real scalar len, real scalar show)
{
    real scalar    i
    real rowvector s
    real matrix    S

    S = J(rows(W), max((1, len)), 0)
    for (i=1; i<=rows(W); i++) {
        if (P.memory & asarray_contains(A, W[i,.])) s = asarray(A, W[i,.])
        else {
            s = gm_score(P, W[i,.])
            evals++
            if (P.memory) asarray(A, W[i,.], s)
            gm_show_score(evals, s, show)
        }
        gm_store_score(S, i, s, len)
    }
    return(S)
}

void gm_show_score(real scalar evals, real rowvector s, real scalar show)
{
    if (show) printf("{txt}evaluation %g: %s\n", evals, invtokens(strofreal(s, "%9.0g")))
}

// Put a score in row i of S; the first usable score fixes the number of columns.
void gm_store_score(real matrix S, real scalar i, real rowvector s, real scalar len)
{
    if (cols(s) < 2) {
        S[i,1] = -1
        return
    }
    if (len >= .) {
        len = cols(s)
        S = S, J(rows(S), len - cols(S), 0)
    }
    if (cols(s) != len) gm_fail("custom fitness/loss returned inconsistent vector lengths")
    S[i,.] = s
}

// Rows of S from best to worst; order() needs negative numbers for descending keys.
real colvector gm_ranking(real matrix S)
    return(order((S, (1::rows(S))), ((-1..-cols(S)), cols(S)+1)))

// Search bounds and a valid starting point.
real rowvector gm_bounds(struct gm_problem scalar P, real rowvector start0,
                         real rowvector low, real rowvector high)
{
    real rowvector start

    low = P.dom[.,1]'; high = P.dom[.,2]'
    if (P.integer) { low = ceil(low); high = floor(high); }
    start = cols(start0) ? start0 : gm_start(low, high)
    if (cols(start) != P.k) gm_fail("starting() must have one value per matching covariate")
    if (any(start :< low) | any(start :> high) | !any(start :> 0)) gm_fail("starting weights must be within the search bounds and not all zero")
    if (P.integer & any(start :!= round(start))) gm_fail("starting weights must be integers for integer search")
    return(start)
}

// Add a generation to the history, and show or record it if asked.
void gm_report(struct gm_result scalar R, real scalar g, real rowvector best, real matrix W,
               real matrix S, real scalar printlevel, real scalar record)
{
    real scalar ok

    ok = best[1] >= 0
    R.hist = R.hist \ (g, (ok ? best[2] : .), (ok ? R.mt.nanch : 0), R.evals)
    if (printlevel >= 2) gm_show_population(S)
    if (record) R.pops = R.pops \ gm_json_population(g, W, S)
    if (printlevel) {
        printf("{txt}generation %3.0f: worst fitness = %9.0g; matched focal units = %g\n",
               g, (ok ? best[2] : .), (ok ? R.mt.nanch : 0))
        displayflush()
    }
}

// Round half to even, as R and NumPy do.
real rowvector gm_round(real rowvector x)
    return((abs(x-floor(x)) :== .5) :* (2:*round(x:/2)) + (abs(x-floor(x)) :!= .5) :* round(x))

real rowvector gm_clip(real rowvector w, real rowvector low, real rowvector high)
    return(colmax(colmin(w \ high) \ low))

// Unit weights; entries outside their bounds move to the rounded midpoint.
real rowvector gm_start(real rowvector low, real rowvector high)
{
    real rowvector s, out
    real scalar    j

    out = (low :> 1) :| (high :< 1)
    s = !out + out :* gm_clip(gm_round((low+high):/2), low, high)
    if (!any(s :> 0)) {
        j = selectindex(high :== max(high))[1]
        s[j] = high[j]
    }
    return(s)
}

real rowvector gm_repair(struct gm_problem scalar P, real rowvector w0,
                         real rowvector low, real rowvector high)
{
    real rowvector w, j
    real scalar    i

    w = gm_clip(w0, low, high)
    if (P.integer) w = round(w)
    if (!any(w :> 0)) {
        j = selectindex(high :> 0)
        i = j[runiformint(1, 1, 1, cols(j))]
        w[i] = high[i]
    }
    return(w)
}

real rowvector gm_random(struct gm_problem scalar P, real rowvector low, real rowvector high)
{
    if (P.integer) return(gm_repair(P, low + floor(runiform(1,P.k) :* (high-low:+1)), low, high))
    return(gm_repair(P, low + runiform(1,P.k) :* (high-low), low, high))
}

// Three distinct integers from 1..n, none equal to skip.
real rowvector gm_three(real scalar n, real scalar skip)
{
    real rowvector r

    do {
        r = runiformint(1, 3, 1, n)
    } while (r[1]==r[2] | r[1]==r[3] | r[2]==r[3] | anyof(r, skip))
    return(r)
}

struct gm_result scalar gm_optimize(struct gm_problem scalar P, real rowvector start0,
                                    real scalar printlevel, real scalar verbose, real scalar record)
{
    struct gm_result scalar R
    real rowvector low, high, start, best, child, p1, p2, mask, r
    real matrix    W, N, S, T
    real colvector o, rank
    real scalar    i, g, len, stale, elite, show, ok
    transmorphic   A

    start = gm_bounds(P, start0, low, high)
    rseed(P.seed)
    show = verbose | printlevel == 3
    A = asarray_create("real", P.k)
    W = J(P.pop, P.k, .)
    W[1,.] = start
    for (i=2; i<=P.pop; i++) W[i,.] = gm_random(P, low, high)
    R.evals = 0; R.hist = J(0, 4, .); R.pops = J(0, 1, "")
    len = .; stale = 0; g = 0; best = J(1, 0, .)
    S = gm_score_all(P, W, A, R.evals, len, show)
    while (1) {
        o = gm_ranking(S)
        if (!cols(best) | cols(best) < cols(S)) ok = 1
        else ok = gm_better(S[o[1],.], best)
        if (ok) {
            best = S[o[1],.]
            R.w  = W[o[1],.]
            R.mt = gm_match_w(P, R.w)
            stale = 0
        }
        else if (g > 0) stale++
        gm_report(R, g, best, W, S, printlevel, record)
        if (stale >= P.wait | (P.hard & g >= P.gens)) break

        if (P.optimizer == "de") {
            // DE/rand/1/bin with deferred updates
            N = W
            for (i=1; i<=P.pop; i++) {
                r = gm_three(P.pop, i)
                mask = runiform(1, P.k) :< P.decross
                mask[runiformint(1, 1, 1, P.k)] = 1
                child  = W[r[1],.] + P.descale :* (W[r[2],.] - W[r[3],.])
                N[i,.] = gm_repair(P, mask :* child + !mask :* W[i,.], low, high)
            }
            T = gm_score_all(P, N, A, R.evals, len, show)
            if (cols(S) < cols(T)) S = S, J(P.pop, cols(T)-cols(S), 0)
            for (i=1; i<=P.pop; i++) {
                if (gm_better(T[i,.], S[i,.])) { W[i,.] = N[i,.]; S[i,.] = T[i,.]; }
            }
        }
        else if (P.optimizer == "random") {
            W[1,.] = R.w
            for (i=2; i<=P.pop; i++) W[i,.] = gm_random(P, low, high)
            S = gm_score_all(P, W, A, R.evals, len, show)
        }
        else {
            elite = max((1, floor(P.pop/10)))
            rank = invorder(o)
            N = W
            N[|1,1 \ elite,P.k|] = W[o[|1 \ elite|], .]
            for (i=elite+1; i<=P.pop; i++) {
                if (runiform(1,1) < .10) {
                    N[i,.] = gm_random(P, low, high)
                    continue
                }
                // two tournament winners, uniform crossover, then mutation
                p1 = W[o[min(rank[gm_three(P.pop, 0)'])], .]
                p2 = W[o[min(rank[gm_three(P.pop, 0)'])], .]
                mask  = runiform(1, P.k) :< .5
                child = mask :* p1 + !mask :* p2
                mask  = runiform(1, P.k) :< P.mutation
                child = child + mask :* rnormal(1, P.k, 0, 1) :* (high-low) :* .15
                N[i,.] = gm_repair(P, child, low, high)
            }
            W = N
            S = gm_score_all(P, W, A, R.evals, len, show)
        }
        g++
    }
    if (best[1] < 0) gm_fail("no candidate produced at least two matched focal observations")
    R.fit = best[|2 \ cols(best)|]
    R.bal = gm_table(P, R.mt)
    R.gen = g
    R.converged = stale >= P.wait
    return(R)
}

void gm_show_population(real matrix S)
{
    real colvector i

    if (cols(S) < 2) return
    i = selectindex(S[.,1] :>= 0)
    if (!rows(i)) return
    printf("{txt}population fitness: min=%9.0g, mean=%9.0g, max=%9.0g; %g feasible candidates\n",
           min(S[i,2]), mean(S[i,2]), max(S[i,2]), rows(i))
}

// ------------------------------------------------- genetic programming
//
// A learned feature is an expression tree over the standardized covariates,
// stored as its prefix words: "mul x1 square x2" is x1*(x2^2), and "" is an
// unused slot. Words are data and are never run as code. Every operation is
// protected and clipped to +/-1e6. The balance checklist, calipers and exact
// matching always refer to the original variables.

real scalar gm_arity(string scalar op)
{
    if (anyof(("square","abs","logabs","sqrtabs","neg"), op)) return(1)
    return(anyof(("add","sub","mul","ratio"), op) ? 2 : 0)
}

// Last word of the subtree that starts at word p.
real scalar gm_tree_end(string rowvector t, real scalar p)
{
    real scalar i, need

    need = 1
    for (i=p; need; i++) need = need - 1 + gm_arity(t[i])
    return(i-1)
}

// Number of operations above word p.
real scalar gm_tree_level(string rowvector t, real scalar p)
{
    real scalar q, level

    level = 0
    for (q=1; q<p; q++) level = level + (gm_tree_end(t, q) >= p)
    return(level)
}

real scalar gm_tree_depth(string rowvector t)
{
    real scalar p, depth

    depth = 0
    for (p=1; p<=cols(t); p++) depth = max((depth, gm_tree_level(t, p)))
    return(depth)
}

real scalar gm_tree_nodes(string rowvector trees)
    return(cols(tokens(invtokens(trees))))

// Swap the subtree at word p of t for the words in s.
string rowvector gm_tree_swap(string rowvector t, real scalar p, string rowvector s)
{
    real scalar e

    e = gm_tree_end(t, p)
    return((p > 1 ? t[|1 \ p-1|] : J(1,0,"")), s, (e < cols(t) ? t[|e+1 \ cols(t)|] : J(1,0,"")))
}

string scalar gm_tree_random(real scalar k, real scalar remaining)
{
    string rowvector ops
    string scalar    op

    if (remaining <= 0 | runiform(1,1) < .25) {
        return(runiform(1,1) < .95 ? "x" + strofreal(runiformint(1,1,1,k)) : "one")
    }
    if (runiform(1,1) < .5) {
        ops = ("square","abs","logabs","sqrtabs","neg")
        return(ops[runiformint(1,1,1,5)] + " " + gm_tree_random(k, remaining-1))
    }
    ops = ("add","sub","mul","ratio")
    op  = ops[runiformint(1,1,1,4)]
    op  = op + " " + gm_tree_random(k, remaining-1)
    return(op + " " + gm_tree_random(k, remaining-1))
}

// "mul x1 square x2" -> "mul(z_age,square(z_income))"; p advances word by word.
string scalar gm_tree_text(string rowvector t, real scalar p, string rowvector names)
{
    string scalar op, s

    op = t[p]
    p++
    if (op == "one") return("1")
    if (!gm_arity(op)) return("z_" + names[strtoreal(substr(op, 2, .))])
    s = op + "(" + gm_tree_text(t, p, names)
    if (gm_arity(op) == 2) s = s + "," + gm_tree_text(t, p, names)
    return(s + ")")
}

// Values of a tree, working backwards through its words with a stack.
real colvector gm_tree_values(string rowvector t, real matrix z)
{
    real matrix    S
    real colvector a, b
    real scalar    i, n

    S = J(rows(z), 0, .)
    for (i=cols(t); i>=1; i--) {
        n = gm_arity(t[i])
        if (n == 0) {
            S = (t[i] == "one" ? J(rows(z), 1, 1) : z[., strtoreal(substr(t[i], 2, .))]), S
            continue
        }
        a = S[.,1]
        if (n == 2) {
            b = S[.,2]
            if      (t[i] == "add") a = a + b
            else if (t[i] == "sub") a = a - b
            else if (t[i] == "mul") a = a :* b
            else                    a = a :/ (1 :+ abs(b))
        }
        else if (t[i] == "square")  a = a :* a
        else if (t[i] == "abs")     a = abs(a)
        else if (t[i] == "logabs")  a = ln1p(abs(a))
        else if (t[i] == "sqrtabs") a = sqrt(abs(a))
        else                        a = -a
        a = gm_limit(a)
        S = cols(S) > n ? (a, S[|1,n+1 \ .,.|]) : a
    }
    return(S[.,1])
}

real matrix gm_limit(real matrix a)
    return((abs(a) :<= 1e6) :* a + (abs(a) :> 1e6) :* sign(a) :* 1e6)

// Add the features in use to the matching problem: Q is P with more columns.
// Returns 0 if a feature in use is constant. w loses its unused entries.
real scalar gm_gp_design(struct gm_problem scalar P, real rowvector weights, string rowvector trees,
                         struct gm_problem scalar Q, real rowvector w, string rowvector used,
                         real matrix F)
{
    real scalar    j, v, mu, va
    real colvector f, d

    Q = P
    w = weights[|1 \ P.k|]
    used = J(1, 0, "")
    F = J(P.n, 0, .)
    for (j=1; j<=cols(trees); j++) {
        if (trees[j] == "" | weights[P.k+j] == 0) continue
        f  = gm_tree_values(tokens(trees[j]), gm_limit(P.z))
        mu = mean(f, P.ow)
        va = mean((f :- mu):^2, P.ow)
        if (sqrt(va) <= max((P.ntol, 1e-12*max(abs(f))))) return(0)
        F = F, f
        used = used, trees[j]
        w = w, weights[P.k+j]
        f = (f :- mu) :/ sqrt(va*P.n/(P.n-1))
        Q.z = Q.z, f
        for (v=1; v<=2; v++) {
            if (P.sq[v] == NULL) continue
            d = rowshape(gm_gap(f[*P.foc[v]], f[*P.can[v]]), rows(*P.sq[v]))
            Q.sq[v] = &(*Q.sq[v], d:*d)
        }
    }
    Q.x = P.x, F
    Q.k = P.k + cols(F)
    Q.cal = P.cal, J(1, cols(F), .)     // no caliper on learned features
    return(1)
}

// The ordinary score, less a charge for each word in the features used.
real rowvector gm_gp_score(struct gm_problem scalar P, real rowvector weights, string rowvector trees)
{
    struct gm_problem scalar Q
    real rowvector   w, s
    string rowvector used
    real matrix      F

    if (!gm_gp_design(P, weights, trees, Q, w, used, F)) return(-1)
    s = gm_score(Q, w)
    if (cols(s) < 2) return(s)
    return((s[1], s[|2 \ cols(s)|] :- P.gppenalty*gm_tree_nodes(used)))
}

real matrix gm_gp_score_all(struct gm_problem scalar P, real matrix W, string matrix trees,
                            transmorphic A, real scalar evals, real scalar len, real scalar show)
{
    real scalar    i
    real rowvector s
    real matrix    S
    string scalar  key

    S = J(rows(W), max((1, len)), 0)
    for (i=1; i<=rows(W); i++) {
        key = invtokens(strofreal(W[i,.], "%21x")) + "|" + invtokens(trees[i,.], "|")
        if (P.memory & asarray_contains(A, key)) s = asarray(A, key)
        else {
            s = gm_gp_score(P, W[i,.], trees[i,.])
            evals++
            if (P.memory) asarray(A, key, s)
            gm_show_score(evals, s, show)
        }
        gm_store_score(S, i, s, len)
    }
    return(S)
}

// Bounds apply to every weight; at least one original covariate stays in use.
real rowvector gm_gp_repair(struct gm_problem scalar P, real rowvector w0,
                            real rowvector low, real rowvector high)
{
    real rowvector w, j
    real scalar    i

    w = gm_clip(w0, low, high)
    if (P.integer) w = round(w)
    if (!any(w[|1 \ P.k|] :> 0)) {
        j = selectindex(high[|1 \ P.k|] :> 0)
        i = j[runiformint(1, 1, 1, cols(j))]
        w[i] = high[i]
    }
    return(w)
}

void gm_gp_random(struct gm_problem scalar P, real rowvector low, real rowvector high,
                  real rowvector w, string rowvector t)
{
    real scalar j

    w = P.integer ? low + floor(runiform(1,cols(low)) :* (high-low:+1)) :
                    low + runiform(1,cols(low)) :* (high-low)
    w = gm_gp_repair(P, w, low, high)
    t = J(1, P.gpfeatures, "")
    for (j=1; j<=P.gpfeatures; j++) t[j] = gm_tree_random(P.k, P.gpdepth)
}

// One slot of a child: inherit a tree, maybe exchange a subtree, maybe mutate.
// A mutated slot whose weight is zero also gets a new weight.
string scalar gm_gp_breed(struct gm_problem scalar P, string scalar a, string scalar b,
                          real scalar w, real scalar top)
{
    string rowvector t, d, c
    real scalar      p, q

    t = tokens(runiform(1,1) < .5 ? a : b)
    d = tokens(b)
    if (cols(t) & cols(d)) {
        if (runiform(1,1) < .5) {
            p = runiformint(1, 1, 1, cols(t))
            q = runiformint(1, 1, 1, cols(d))
            c = gm_tree_swap(t, p, d[|q \ gm_tree_end(d, q)|])
            if (gm_tree_depth(c) <= P.gpdepth) t = c
        }
    }
    if (runiform(1,1) < P.mutation | (!cols(t) & runiform(1,1) < .25)) {
        if (!cols(t)) t = "x" + strofreal(runiformint(1, 1, 1, P.k))
        p = runiformint(1, 1, 1, cols(t))
        t = gm_tree_swap(t, p, tokens(gm_tree_random(P.k, P.gpdepth - gm_tree_level(t, p))))
        if (w == 0) w = runiform(1,1)*top
    }
    return(invtokens(t))
}

// Evolve weights and features together. On return P includes the features.
struct gm_result scalar gm_gp_optimize(struct gm_problem scalar P, real rowvector start0,
                                       real scalar printlevel, real scalar verbose, real scalar record)
{
    struct gm_result scalar  R
    struct gm_problem scalar Q
    real rowvector   low, high, start, best, bw, w, mask
    string rowvector bt, t, used
    real matrix      W, N, S, F
    string matrix    G, H
    real colvector   o, rank
    real scalar      i, j, g, p1, p2, len, stale, elite, show, ok
    transmorphic     A

    start = gm_bounds(P, start0, low, high)
    low  = low,  J(1, P.gpfeatures, 0)
    high = high, J(1, P.gpfeatures, P.integer ? floor(P.gpmax) : P.gpmax)
    rseed(P.seed)
    show = verbose | printlevel == 3
    A = asarray_create()
    W = J(P.pop, cols(low), 0)
    G = J(P.pop, P.gpfeatures, "")
    W[1,.] = start, J(1, P.gpfeatures, 0)           // plain GenMatch is always a candidate
    for (i=2; i<=P.pop; i++) {
        gm_gp_random(P, low, high, w=., t="")
        W[i,.] = w; G[i,.] = t
    }
    // Begin with the squares of the covariates among the candidates.
    for (i=2; i<=min((P.pop, P.k+1)); i++) {
        W[i,.] = start, min((1, high[P.k+1])), J(1, P.gpfeatures-1, 0)
        G[i,.] = "square x" + strofreal(i-1), J(1, P.gpfeatures-1, "")
    }
    R.evals = 0; R.hist = J(0, 4, .); R.pops = J(0, 1, "")
    len = .; stale = 0; g = 0; best = J(1, 0, .)
    elite = max((1, floor(P.pop/10)))
    while (1) {
        S = gm_gp_score_all(P, W, G, A, R.evals, len, show)
        o = gm_ranking(S)
        if (!cols(best) | cols(best) < cols(S)) ok = 1
        else ok = gm_better(S[o[1],.], best)
        if (ok) {
            best = S[o[1],.]
            bw = W[o[1],.]; bt = G[o[1],.]
            if (best[1] >= 0) {
                (void) gm_gp_design(P, bw, bt, Q, w, used, F)
                R.mt = gm_match_w(Q, w)
            }
            stale = 0
        }
        else if (g > 0) stale++
        gm_report(R, g, best, W, S, printlevel, record)
        if (stale >= P.wait | (P.hard & g >= P.gens)) break

        rank = invorder(o)
        N = W; H = G
        N[|1,1 \ elite,.|] = W[o[|1 \ elite|], .]
        H[|1,1 \ elite,.|] = G[o[|1 \ elite|], .]
        for (i=elite+1; i<=P.pop; i++) {
            if (runiform(1,1) < .1) {
                gm_gp_random(P, low, high, w, t)
                N[i,.] = w; H[i,.] = t
                continue
            }
            p1 = o[min(rank[gm_three(P.pop, 0)'])]
            p2 = o[min(rank[gm_three(P.pop, 0)'])]
            mask = runiform(1, cols(low)) :< .5
            w    = mask :* W[p1,.] + !mask :* W[p2,.]
            mask = runiform(1, cols(low)) :< P.mutation
            w    = w + mask :* rnormal(1, cols(low), 0, 1) :* (high-low) :* .15
            for (j=1; j<=P.gpfeatures; j++) {
                ok = w[P.k+j]
                H[i,j] = gm_gp_breed(P, G[p1,j], G[p2,j], ok, high[P.k+j])
                w[P.k+j] = ok
            }
            N[i,.] = gm_gp_repair(P, w, low, high)
        }
        W = N; G = H
        g++
    }
    if (best[1] < 0) gm_fail("no GP candidate produced at least two matched focal observations")
    (void) gm_gp_design(P, bw, bt, Q, w, used, F)
    P = Q
    R.w = w
    R.trees = used
    R.features = F
    R.selection = best[|2 \ cols(best)|]
    R.fit = gm_fitness(P, R.mt)
    R.bal = gm_table(P, R.mt)
    R.gen = g
    R.converged = stale >= P.wait
    return(R)
}

// --------------------------------------------------------- Stata layer

pointer(function) scalar gm_callback(string scalar name, string scalar option)
{
    pointer(function) scalar f

    if (name == "") return(NULL)
    if (strpos(name, ":")) gm_fail(option + "() takes the name of a Mata function; Python functions are no longer supported")
    f = findexternal(name + "()")
    if (f == NULL) gm_fail(option + "(): Mata function " + name + "() not found")
    return(f)
}

// Fill the problem's options from the calling program's local macros.
void gm_options(struct gm_problem scalar P)
{
    P.estimand  = st_local("estimand")
    P.objective = st_local("objective")
    P.loss      = st_local("loss")
    P.optimizer = st_local("optimizer")
    P.ksmethod  = st_local("ksmethod")
    P.m      = strtoreal(st_local("m"))
    P.pop    = strtoreal(st_local("popsize"))
    P.gens   = strtoreal(st_local("generations"))
    P.wait   = strtoreal(st_local("wait"))
    P.seed   = strtoreal(st_local("seed"))
    P.nboots = strtoreal(st_local("nboots"))
    P.tol      = strtoreal(st_local("dtolerance"))
    P.ntol     = strtoreal(st_local("tolerance"))
    P.mutation = strtoreal(st_local("mutation"))
    P.descale  = strtoreal(st_local("descale"))
    P.decross  = strtoreal(st_local("decrossover"))
    P.gpfeatures = strtoreal(st_local("gpfeatures"))
    P.gpdepth    = strtoreal(st_local("gpdepth"))
    P.gppenalty  = strtoreal(st_local("gppenalty"))
    P.gpmax      = strtoreal(st_local("maxweight"))
    P.repl    = st_local("noreplacement") == ""
    P.ties    = st_local("noties") == ""
    P.ks      = st_local("noks") == ""
    P.paired  = st_local("unpaired") == ""
    P.integer = st_local("integer") != ""
    P.memory  = st_local("nomemory") == ""
    P.hard    = st_local("softlimit") == ""
    P.fitf  = gm_callback(st_local("fitfunction"), "fitfunction")
    P.lossf = gm_callback(st_local("lossfunction"), "lossfunction")
}

// Stata matrices and JSON cannot hold the maxdouble() stand-in for infinity.
real matrix gm_finite(real matrix A)
{
    real matrix B

    B = A
    _editvalue(B,  maxdouble(), .)
    _editvalue(B, -maxdouble(), .)
    return(B)
}

// restrict() rows use dataset observation numbers; keep those in the sample.
real matrix gm_restrictions(string scalar name, real colvector sample)
{
    real matrix    R
    real colvector pos

    if (name == "") return(J(0, 3, .))
    R = st_matrix(name)
    if (cols(R) != 3) gm_fail("restrict() must have three columns (original observation i, j, distance)")
    if (hasmissing(R) | any(R[.,(1,2)] :!= floor(R[.,(1,2)])) | any(R[.,(1,2)] :< 1) |
        any(R[.,(1,2)] :> st_nobs()) | any(R[.,1] :== R[.,2])) {
        gm_fail("restrict() indices must be distinct original 1-based observation numbers")
    }
    pos = J(st_nobs(), 1, .)
    pos[sample] = 1::rows(sample)
    R = pos[R[.,1]], pos[R[.,2]], R[.,3]
    return(select(R, R[.,1] :< . :& R[.,2] :< .))
}

real rowvector gm_fixed_weights(string scalar name, real scalar k)
{
    real matrix W

    W = st_matrix(name)
    if (k > 1 & rows(W) == k & cols(W) == k) {
        if (any(W :!= diag(diagonal(W)))) gm_fail("weights() only accepts diagonal matrices or row/column vectors")
        return(diagonal(W)')
    }
    if ((rows(W) != 1 & cols(W) != 1) | length(W) != k) gm_fail("weights() has incorrect dimensions")
    return(rowshape(W, 1))
}

// Detects changed values or row order; _datasignature alone ignores order.
string scalar gm_sign(string scalar vars)
{
    stata("quietly _datasignature " + vars + ", nonames")
    return(st_global("r(datasignature)") + ":" +
           strofreal(hash1(st_data(., tokens(vars)), ., 2), "%15.0f"))
}

// Learned features become variables, so that gm_match can reuse the design.
// Returns the names of all matching covariates.
string rowvector gm_gp_save(struct gm_problem scalar P, struct gm_result scalar R,
                            string rowvector xv, real colvector sample)
{
    string rowvector names, text
    real matrix      scaling
    real colvector   v
    real scalar      j, k, p

    k = cols(xv)
    scaling = mean(P.x[|1,1 \ .,k|], P.ow)
    scaling = (scaling \ sqrt(mean((P.x[|1,1 \ .,k|] :- scaling):^2, P.ow) :* (P.n/(P.n-1))))'
    names = text = J(1, cols(R.trees), "")
    for (j=1; j<=cols(names); j++) {
        names[j] = st_local("gpprefix") + strofreal(j)
        text[j]  = gm_tree_text(tokens(R.trees[j]), p=1, xv)
        v = J(st_nobs(), 1, .)
        v[sample] = R.features[.,j]
        st_store(., st_addvar("double", names[j]), v)
        st_varlabel(names[j], substr("GP: " + text[j], 1, 80))
    }
    printf("{txt}GP selected %g learned features (%g expression nodes).\n", cols(names), gm_tree_nodes(R.trees))
    for (j=1; j<=cols(names); j++) printf("{txt}%s = %s\n", names[j], text[j])
    st_matrix(st_local("gm_smat"), scaling)
    st_matrix(st_local("gm_gmat"), gm_finite(R.selection))
    st_local("gm_gp_features", invtokens(names))
    st_local("gm_gp_expressions", invtokens(text))
    st_local("gm_gp_nodes", strofreal(gm_tree_nodes(R.trees)))
    st_local("gm_gp_json", "{" + gm_json_key("input_covariates") + gm_json_names(xv) + ", " +
        gm_json_key("features") + gm_json_names(names) + ", " +
        gm_json_key("expressions") + gm_json_names(text) + ", " +
        gm_json_key("scaling") + gm_json_mat(scaling) + ", " +
        gm_json_key("nodes") + gm_json_num(gm_tree_nodes(R.trees)) + ", " +
        gm_json_key("penalty") + gm_json_num(P.gppenalty) + ", " +
        gm_json_key("selection_score") + gm_json_vec(R.selection) + "}")
    st_local("gm_covariates", invtokens((xv, names)))
    st_local("gm_source", invtokens((tokens(st_local("gm_source")), names)))
    return((xv, names))
}

void gm_run_match()
{
    struct gm_problem scalar P
    struct gm_result scalar  R
    string rowvector xv, bv
    string scalar    treat, touse, owv, path
    real colvector   sample, keep, f1, y, use
    real rowvector   exact, cal, w, v
    real scalar      j, lo, hi, drops, level, record

    xv = tokens(st_local("varlist")); bv = tokens(st_local("balance"))
    treat = st_local("treatment"); touse = st_local("touse"); owv = st_local("obsweights")
    path = st_local("projectpath")
    gm_options(P)
    P.x  = st_data(., xv, touse)
    P.b  = st_data(., bv, touse)
    P.tr = st_data(., treat, touse)
    P.ow = owv == "" ? J(rows(P.x), 1, 1) : st_data(., owv, touse)
    sample = selectindex(st_data(., touse))
    if (sum(P.tr) == 0 | sum(!P.tr) == 0) gm_fail("at least two observations in each treatment group are required")

    drops = 0
    if (st_local("commonsupport") != "") {
        // overlap of the two groups' ranges of the first matching covariate
        f1 = P.x[.,1]
        lo = max((min(select(f1, P.tr)), min(select(f1, !P.tr))))
        hi = min((max(select(f1, P.tr)), max(select(f1, !P.tr))))
        keep = selectindex(f1 :>= lo-P.tol :& f1 :<= hi+P.tol)
        drops = rows(f1) - rows(keep)
        P.x = P.x[keep,.]; P.b = P.b[keep,.]; P.tr = P.tr[keep]; P.ow = P.ow[keep]
        sample = sample[keep]
    }

    exact = J(1, cols(xv), 0)
    v = J(1, 0, .)
    if (st_local("exact") != "") {
        for (j=1; j<=cols(xv); j++) exact[j] = anyof(tokens(st_local("exact")), xv[j])
        for (j=1; j<=cols(tokens(st_local("exact"))); j++) {
            if (!anyof(xv, tokens(st_local("exact"))[j])) gm_fail("exact() variables must also appear in the matching varlist")
        }
    }
    cal = strtoreal(tokens(st_local("caliper")))
    if (st_local("domains") != "") P.dom = st_matrix(st_local("domains"))
    else {
        lo = strtoreal(st_local("minweight")); hi = strtoreal(st_local("maxweight"))
        if (!(lo >= 0 & lo < hi)) gm_fail("require 0 <= minweight < maxweight")
        P.dom = J(cols(xv), 1, (lo, hi))
    }
    gm_setup(P, cal, exact, gm_restrictions(st_local("restrict"), sample))

    if (st_local("weights") != "") {
        R.w   = gm_fixed_weights(st_local("weights"), P.k)
        R.mt  = gm_match_w(P, R.w)
        if (R.mt.nanch < 2) gm_fail("fewer than two focal observations were matched")
        R.fit = gm_fitness(P, R.mt)
        R.bal = gm_table(P, R.mt)
        R.hist = (0, R.fit[1], R.mt.nanch, 1)
        R.gen = 0; R.evals = 1; R.converged = 0
        R.pops = J(0, 1, "")
    }
    else {
        level = strtoreal(st_local("printlevel"))
        if (!anyof((0,1,2,3), level)) gm_fail("printlevel() must be 0, 1, 2, or 3")
        if (st_local("nolog") != "") level = 0
        record = level == 3 & path != ""
        v = strtoreal(tokens(st_local("starting")))
        if (P.optimizer == "gp") R = gm_gp_optimize(P, v, level, st_local("verbose") != "", record)
        else                     R = gm_optimize(P, v, level, st_local("verbose") != "", record)
    }
    gm_sort_pairs(R.mt)

    // The outcome never affects the design; missing values stop the command.
    if (st_local("outcome") != "") {
        y = st_data(., st_local("outcome"))[sample]
        if (hasmissing(y)) gm_fail("outcome must be finite for every observation in the design sample")
        st_local("gm_effect", strofreal(sum(R.mt.w :* (y[R.mt.t] - y[R.mt.c])) / sum(R.mt.w), "%21x"))
    }

    st_matrix(st_local("gm_wmat"), diag(gm_ridge(P, R.w)))
    st_matrix(st_local("gm_bmat"), R.bal)
    st_matrix(st_local("gm_fmat"), gm_finite(R.fit))
    st_matrix(st_local("gm_hmat"), gm_finite(R.hist))
    st_matrix(st_local("gm_cmat"), P.cal)
    st_matrix(st_local("gm_pmat"), R.w)
    st_matrix(st_local("gm_vmat"), gm_finite(anyof(("pvals","smd"), P.objective) ? R.fit : -R.fit))
    st_local("gm_n",  strofreal(P.n, "%15.0f"))
    st_local("gm_nt", strofreal(sum(P.tr), "%15.0f"))
    st_local("gm_nc", strofreal(sum(!P.tr), "%15.0f"))
    st_local("gm_matched", strofreal(R.mt.nanch, "%15.0f"))
    st_local("gm_dropped", strofreal(P.nanchors - R.mt.nanch, "%15.0f"))
    st_local("gm_pairs",   strofreal(rows(R.mt.t), "%15.0f"))
    st_local("gm_gen",  strofreal(R.gen, "%15.0f"))
    st_local("gm_eval", strofreal(R.evals, "%15.0f"))
    st_local("gm_converged", strofreal(R.converged))
    st_local("gm_support_dropped", strofreal(drops, "%15.0f"))
    st_local("gm_wn", strofreal(sum(R.mt.w), "%21x"))

    if (P.optimizer == "gp") xv = gm_gp_save(P, R, xv, sample)
    st_local("gm_signature", gm_sign(st_local("gm_source")))
    if (path != "") gm_json_write(path, P, R, xv, bv, sample)
    if (st_local("generate") != "") {
        use = J(st_nobs(), 1, 0)
        for (j=1; j<=rows(R.mt.t); j++) {
            use[sample[R.mt.t[j]]] = use[sample[R.mt.t[j]]] + R.mt.w[j]
            use[sample[R.mt.c[j]]] = use[sample[R.mt.c[j]]] + R.mt.w[j]
        }
        st_store(., st_addvar("double", st_local("generate")), use)
        st_varlabel(st_local("generate"), "Total genetic matching usage weight (both sides)")
    }
    gm_pair_frame(R.mt, sample, treat, owv)
}

// Pairs go to a new frame; row 1 also records how they were made.
void gm_pair_frame(struct gm_matches scalar M, real colvector sample,
                   string scalar treat, string scalar owv)
{
    string scalar home

    home = st_framecurrent()
    st_framecreate(st_local("pairs"))
    st_framecurrent(st_local("pairs"))
    (void) st_addvar("double", ("treated_obs", "control_obs", "anchor_obs", "pair_weight", "distance"))
    (void) st_addvar("strL", ("_gm_signature", "_gm_source", "_gm_sample", "_gm_treat", "_gm_obsweight"))
    st_addobs(rows(M.t))
    st_store(., (1,2,3,4,5), (sample[M.t], sample[M.c], sample[M.anchor], M.w, M.d))
    st_sstore(1, "_gm_signature", st_local("gm_signature"))
    st_sstore(1, "_gm_source", st_local("gm_source"))
    st_sstore(1, "_gm_sample", invtokens(strofreal(sample', "%15.0f")))
    st_sstore(1, "_gm_treat", treat)
    st_sstore(1, "_gm_obsweight", owv)
    if (st_local("gm_gp_json") != "") {
        (void) st_addvar("strL", "_gm_gp")
        st_sstore(1, "_gm_gp", st_local("gm_gp_json"))
    }
    st_varlabel("distance", "Squared distance in standardized matching covariates")
    st_varlabel("pair_weight", "Focal unit weight divided among its neighbors")
    st_framecurrent(home)
}

// Balance of any covariates for an existing pair frame.
void gm_run_balance()
{
    struct gm_problem scalar P
    struct gm_matches scalar M
    string scalar  home, treat, owv
    real colvector sample, pos, a
    real matrix    R
    real scalar    j

    home = st_framecurrent()
    st_framecurrent(st_local("pairs"))
    R = st_data(., ("treated_obs", "control_obs", "anchor_obs", "pair_weight", "distance"))
    sample = strtoreal(tokens(st_sdata(1, "_gm_sample")))'
    treat = st_sdata(1, "_gm_treat")
    owv   = st_sdata(1, "_gm_obsweight")
    st_framecurrent(home)
    if (treat != st_local("treatment")) gm_fail("treatment() must be the treatment variable used for matching")
    if (hasmissing(R) | any(R[.,4] :<= 0)) gm_fail("pair frame contains invalid weights or missing values")

    P.b  = st_data(., tokens(st_local("varlist")))[sample, .]
    P.tr = st_data(., treat)[sample]
    P.ow = owv == "" ? J(rows(sample), 1, 1) : st_data(., owv)[sample]
    if (hasmissing(P.b) | hasmissing(P.tr)) {
        gm_fail("balance covariates/treatment contain missing values in the original design sample")
    }
    P.n = rows(P.b); P.nb = cols(P.b)
    P.ntol = sqrt(epsilon(1))
    P.ks = st_local("noks") == ""; P.paired = st_local("unpaired") == ""
    P.nboots = strtoreal(st_local("nboots")); P.seed = strtoreal(st_local("seed"))
    P.ksmethod = st_local("ksmethod")
    if (!anyof(("auto","asymptotic","exact"), P.ksmethod)) gm_fail("ksmethod must be asymptotic, auto, or exact")
    if (P.nboots < 0 | P.seed < 0 | P.seed > 2147483647) gm_fail("nboots() and seed() must be nonnegative integers")

    pos = J(st_nobs(), 1, .)
    pos[sample] = 1::P.n
    if (any(R[.,(1,2,3)] :< 1) | any(R[.,(1,2,3)] :> st_nobs()) | any(R[.,(1,2,3)] :!= floor(R[.,(1,2,3)]))) {
        gm_fail("pair frame contains observation numbers outside the design sample")
    }
    M.t = pos[R[.,1]]; M.c = pos[R[.,2]]; a = pos[R[.,3]]
    if (hasmissing(M.t) | hasmissing(M.c) | hasmissing(a)) gm_fail("pair frame contains observation numbers outside the design sample")
    if (any(P.tr[M.t] :!= 1) | any(P.tr[M.c] :!= 0)) gm_fail("pair frame treatment labels are inconsistent with the data")
    M.w = R[.,4]
    M.net = J(P.n, 1, 0)
    for (j=1; j<=rows(R); j++) {
        M.net[M.t[j]] = M.net[M.t[j]] + 1
        M.net[M.c[j]] = M.net[M.c[j]] - 1
    }
    gm_columns(P)
    st_matrix(st_local("gm_bmat"), gm_table(P, M))
}

// --------------------------------------------------------- run records

string scalar gm_json_num(real scalar v)
{
    string scalar s

    if (v >= . | abs(v) == maxdouble()) return("null")
    s = strofreal(v, "%21.0g")
    // JSON needs a digit before the decimal point
    if (substr(s, 1, 1) == ".")  s = "0" + s
    if (substr(s, 1, 2) == "-.") s = "-0" + substr(s, 2, .)
    return(s)
}

string scalar gm_json_vec(real rowvector v)
{
    string rowvector s
    real scalar      i

    s = J(1, cols(v), "")
    for (i=1; i<=cols(v); i++) s[i] = gm_json_num(v[i])
    return("[" + invtokens(s, ",") + "]")
}

string scalar gm_json_mat(real matrix A)
{
    string rowvector s
    real scalar      i

    s = J(1, rows(A), "")
    for (i=1; i<=rows(A); i++) s[i] = gm_json_vec(A[i,.])
    return("[" + invtokens(s, ",") + "]")
}

string scalar gm_json_names(string rowvector s)
    return(cols(s) ? "[" + invtokens(char(34) :+ s :+ char(34), ",") + "]" : "[]")

string scalar gm_json_key(string scalar key)
    return(char(34) + key + char(34) + ": ")

string scalar gm_json_population(real scalar g, real matrix W, real matrix S)
{
    return("{" + gm_json_key("generation") + strofreal(g) + ", " + gm_json_key("weights") +
           gm_json_mat(W) + ", " + gm_json_key("scores") + gm_json_mat(S) + "}")
}

// fopen(,"w") refuses an existing file, so earlier records are never overwritten.
void gm_json_write(string scalar path, struct gm_problem scalar P, struct gm_result scalar R,
                   string rowvector xv, string rowvector bv, real colvector sample)
{
    real scalar fh, i

    if (fileexists(path)) {
        errprintf("projectpath() file already exists: %s\n", path)
        exit(602)
    }
    fh = fopen(path, "w")
    fput(fh, "{")
    fput(fh, gm_json_key("engine") + char(34) + "mata" + char(34) + ",")
    fput(fh, gm_json_key("optimizer") + char(34) + P.optimizer + char(34) + ",")
    fput(fh, gm_json_key("seed") + gm_json_num(P.seed) + ",")
    fput(fh, gm_json_key("covariates") + gm_json_names(xv) + ",")
    fput(fh, gm_json_key("balancevars") + gm_json_names(bv) + ",")
    fput(fh, gm_json_key("par") + gm_json_vec(R.w) + ",")
    fput(fh, gm_json_key("fitness") + gm_json_vec(R.fit) + ",")
    fput(fh, gm_json_key("history") + gm_json_mat(R.hist) + ",")
    fput(fh, gm_json_key("evaluations") + gm_json_num(R.evals) + ",")
    fput(fh, gm_json_key("converged") + (R.converged ? "true" : "false") + ",")
    fput(fh, gm_json_key("source_signature") + char(34) + st_local("gm_signature") + char(34) + ",")
    if (st_local("gm_gp_json") != "") fput(fh, gm_json_key("gp") + st_local("gm_gp_json") + ",")
    fput(fh, gm_json_key("pairs") + gm_json_mat((sample[R.mt.t], sample[R.mt.c], sample[R.mt.anchor], R.mt.w, R.mt.d)) + ",")
    fput(fh, gm_json_key("populations") + "[")
    for (i=1; i<=rows(R.pops); i++) fput(fh, R.pops[i] + (i < rows(R.pops) ? "," : ""))
    fput(fh, "]")
    fput(fh, "}")
    fclose(fh)
}
end
