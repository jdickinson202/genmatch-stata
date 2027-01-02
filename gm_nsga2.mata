*! gm_nsga2.mata 0.6.1 02jan2027
* NSGA-II weight-search prototype for genmatch-stata. GPL-3.0-only.
* Loaded by gm_nsga2.ado after gm_engine.mata.
*
* Three objectives, all minimized: worst absolute SMD, dropped share of focal
* units, and the RMS covariate gap on a fixed standardized scale. Outcomes
* never enter the search. Method: Deb et al. (2002), doi:10.1109/4235.996017.
* Missing (.) stands for infinity: it exceeds every number and equals itself.
version 16.0
mata:
mata set matastrict on

struct gm_designs {
    real matrix    W, V     // one row per evaluated design: weights, objectives
    real colvector n        // matched focal units
}

// Front number of each row: 0 is nondominated, 1 is nondominated without 0, ...
real colvector gm_nsga_rank(real matrix V)
{
    real colvector rank, left, dominated
    real scalar    i, level

    rank = J(rows(V), 1, .)
    for (level=0; missing(rank); level++) {
        left = selectindex(rank :>= .)
        dominated = J(rows(left), 1, 0)
        for (i=1; i<=rows(left); i++) {
            dominated[i] = any(rowmin(V[left,.] :<= V[left[i],.]) :& rowmax(V[left,.] :< V[left[i],.]))
        }
        left = select(left, !dominated)
        rank[left] = J(rows(left), 1, level)
    }
    return(rank)
}

// Crowding distance within one front; the ends of each objective are infinite.
real colvector gm_nsga_crowd(real matrix V)
{
    real colvector d, o
    real scalar    j, n, span

    n = rows(V)
    if (n <= 2) return(J(n, 1, .))
    d = J(n, 1, 0)
    for (j=1; j<=cols(V); j++) {
        if (hasmissing(V[.,j])) continue
        o = order((V[.,j], (1::n)), (1,2))
        span = V[o[n],j] - V[o[1],j]
        if (span <= 0) continue
        d[o[(1\n)]] = J(2, 1, .)
        d[o[|2 \ n-1|]] = d[o[|2 \ n-1|]] + (V[o[|3 \ n|],j] - V[o[|1 \ n-2|],j]) :/ span
    }
    return(d)
}

void gm_nsga_sort(real matrix V, real colvector rank, real colvector crowd)
{
    real scalar    level
    real colvector i

    rank = gm_nsga_rank(V)
    crowd = J(rows(V), 1, .)
    for (level=0; level<=max(rank); level++) {
        i = selectindex(rank :== level)
        crowd[i] = gm_nsga_crowd(V[i,.])
    }
}

// Best rows by front; the front that does not fit is cut by crowding.
real colvector gm_nsga_survivors(real matrix V, real scalar size)
{
    real colvector rank, crowd, keep, i
    real scalar    level

    gm_nsga_sort(V, rank=., crowd=.)
    keep = J(0, 1, .)
    for (level=0; rows(keep)<size; level++) {
        i = selectindex(rank :== level)
        if (rows(keep) + rows(i) > size) {
            i = i[order((crowd[i], i), (-1,2))]
            i = i[|1 \ size-rows(keep)|]
        }
        keep = keep \ i
    }
    return(keep)
}

// Rows of V that are finite, distinct and nondominated, in order of V.
real colvector gm_nsga_pareto(real matrix V)
{
    real colvector i, first

    i = selectindex(rowmissing(V) :== 0)
    if (!rows(i)) return(J(0, 1, .))
    i = i[order((V[i,.], i), (1..cols(V)+1))]
    first = J(rows(i), 1, 1)
    if (rows(i) > 1) first[|2 \ .|] = rowmax(V[i[|2 \ .|],.] :!= V[i[|1 \ rows(i)-1|],.])
    i = select(i, first)
    return(select(i, gm_nsga_rank(V[i,.]) :== 0))
}

// Lowest worst SMD among designs that keep enough units; if none does, the
// design that keeps the most.
real scalar gm_nsga_choose(real matrix V, real colvector front, real scalar minret)
{
    real colvector ok

    if (!(minret >= 0 & minret <= 1)) gm_fail("minretention() must be between zero and one")
    if (!rows(front)) gm_fail("no finite feasible matching design found")
    ok = select(front, 1 :- V[front,2] :>= minret-1e-12)
    if (rows(ok)) return(ok[order((V[ok,(1,3,2)], (1::rows(ok))), (1..4))[1]])
    return(front[order((V[front,(2,1,3)], (1::rows(front))), (1..4))[1]])
}

// Match with w and add the design to the archive.
void gm_nsga_evaluate(struct gm_problem scalar P, real rowvector w, struct gm_designs scalar D)
{
    struct gm_matches scalar M
    real rowvector v

    M = gm_match_w(P, w)
    v = (., ., .)
    if (M.nanch >= 2) {
        v = -gm_fitness(P, M)[1], 1 - M.nanch/P.nanchors,
            sqrt(mean(rowsum((P.z[M.t,.] - P.z[M.c,.]):^2) :/ P.k, M.w))
        if (v[1] >= maxdouble()) v[1] = .
    }
    D.W = D.W \ w
    D.V = D.V \ v
    D.n = D.n \ M.nanch
}

real scalar gm_nsga_parent(real colvector rank, real colvector crowd)
{
    real scalar a, b

    a = runiformint(1, 1, 1, rows(rank))
    do {
        b = runiformint(1, 1, 1, rows(rank))
    } while (a == b)
    if (rank[a]  != rank[b])  return(rank[a]  < rank[b]  ? a : b)
    if (crowd[a] != crowd[b]) return(crowd[a] > crowd[b] ? a : b)
    return(runiform(1,1) < .5 ? a : b)
}

// Bounded polynomial mutation with index 20.
real rowvector gm_nsga_mutate(struct gm_problem scalar P, real rowvector w0,
                              real rowvector low, real rowvector high)
{
    real rowvector w
    real scalar    j, u, width

    w = w0
    for (j=1; j<=P.k; j++) {
        width = high[j] - low[j]
        if (width == 0 | runiform(1,1) >= P.mutation) continue
        u = runiform(1,1)
        if (u <= .5) u = (2*u + (1-2*u)*(1-(w[j]-low[j])/width)^21)^(1/21) - 1
        else         u = 1 - (2*(1-u) + 2*(u-.5)*(1-(high[j]-w[j])/width)^21)^(1/21)
        w[j] = w[j] + u*width
    }
    return(gm_repair(P, w, low, high))
}

// Fixed budget: population*(generations+1) matches, no cache, no early stop.
struct gm_designs scalar gm_nsga2(struct gm_problem scalar P, real rowvector start0)
{
    struct gm_designs scalar D
    real rowvector low, high, a, b, u, beta
    real colvector pop, rank, crowd     // pop holds row numbers of the archive
    real scalar    i, g, side, made

    if (P.objective != "smd") gm_fail("gm_nsga2 requires objective(smd)")
    a = gm_bounds(P, start0, low, high)
    rseed(P.seed)
    D.W = J(0, P.k, .); D.V = J(0, 3, .); D.n = J(0, 1, .)
    gm_nsga_evaluate(P, a, D)
    for (i=2; i<=P.pop; i++) gm_nsga_evaluate(P, gm_random(P, low, high), D)
    pop = 1::P.pop
    for (g=1; g<=P.gens; g++) {
        gm_nsga_sort(D.V[pop,.], rank=., crowd=.)
        for (made=0; made<P.pop; ) {
            a = D.W[pop[gm_nsga_parent(rank, crowd)], .]
            b = D.W[pop[gm_nsga_parent(rank, crowd)], .]
            // simulated binary crossover with index 15: two children
            u = runiform(1, P.k)
            beta = (u :<= .5) :* (2:*u):^(1/16) + (u :> .5) :* (1 :/ (2:*(1:-u))):^(1/16)
            for (side=1; side>=-1 & made<P.pop; side=side-2) {
                gm_nsga_evaluate(P, gm_nsga_mutate(P,
                    gm_repair(P, ((a+b) + side:*beta:*(a-b)):/2, low, high), low, high), D)
                made++
            }
        }
        pop = pop \ ((rows(D.n)-P.pop+1)::rows(D.n))
        pop = pop[gm_nsga_survivors(D.V[pop,.], P.pop)]
    }
    return(D)
}

// Called by gm_nsga2.ado.
void gm_run_nsga2()
{
    struct gm_problem scalar P
    struct gm_designs scalar D
    string rowvector xv
    string scalar    home
    real rowvector   exact
    real colvector   front
    real scalar      j, best

    xv = tokens(st_local("varlist"))
    gm_options(P)
    P.x  = st_data(., xv, st_local("touse"))
    P.b  = st_data(., tokens(st_local("balance")), st_local("touse"))
    P.tr = st_data(., st_local("treatment"), st_local("touse"))
    P.ow = J(rows(P.x), 1, 1)
    P.dom = J(cols(xv), 1, strtoreal((st_local("minweight"), st_local("maxweight"))))
    exact = J(1, cols(xv), 0)
    for (j=1; j<=cols(xv); j++) exact[j] = anyof(tokens(st_local("exact")), xv[j])
    gm_setup(P, strtoreal(tokens(st_local("caliper"))), exact, J(0, 3, .))

    D = gm_nsga2(P, strtoreal(tokens(st_local("starting"))))
    front = gm_nsga_pareto(D.V)
    best  = gm_nsga_choose(D.V, front, strtoreal(st_local("minretention")))

    st_matrix(st_local("wmat"), diag(D.W[best,.]))
    st_local("max_smd",   strofreal(D.V[best,1], "%21x"))
    st_local("retention", strofreal(1-D.V[best,2], "%21x"))
    st_local("rms_gap",   strofreal(D.V[best,3], "%21x"))
    st_local("matched",   strofreal(D.n[best]))
    st_local("evaluations", strofreal(rows(D.n)))
    st_local("choice", strofreal(selectindex(front :== best)))

    home = st_framecurrent()
    st_framecreate(st_local("frontier"))
    st_framecurrent(st_local("frontier"))
    (void) st_addvar("double", ("design", "retention", "max_smd", "rms_gap", "matched"))
    for (j=1; j<=cols(xv); j++) {
        (void) st_addvar("double", "w" + strofreal(j))
        st_varlabel("w" + strofreal(j), "Weight of " + xv[j])
    }
    st_addobs(rows(front))
    st_store(., ., ((1::rows(front)), 1:-D.V[front,2], D.V[front,(1,3)], D.n[front], D.W[front,.]))
    st_framecurrent(home)
}
end
