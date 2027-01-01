* Genetic programming and NSGA-II building blocks against saved answers from
* the original Python engine (tests/python_reference/make_search_reference.py).
version 16.0
gm_load
run "$GM_ROOT/gm_nsga2.mata"
clear
quietly infile double v using "$GM_ROOT/tests/reference_values/search_reference.txt"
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
void near(real matrix A, real matrix B, real scalar tol, string scalar what)
{
    if (rows(A) != rows(B) | cols(A) != cols(B)) _error(9, what + ": wrong size")
    if (any((A :>= .) :!= (B :>= .))) _error(9, what + ": missing values differ")
    if (length(A)) if (max(reldif(editmissing(A,0), editmissing(B,0))) > tol) _error(9, what + ": values differ")
}
void defaults(struct gm_problem scalar P, real scalar k)
{
    P.loss = "lexical"; P.ksmethod = "auto"; P.ties = P.paired = P.memory = P.hard = 1
    P.pop = P.gens = 100; P.wait = 4; P.seed = 12345; P.nboots = P.integer = 0
    P.tol = 1e-5; P.ntol = sqrt(epsilon(1)); P.mutation = .2; P.descale = .8; P.decross = .7
    P.fitf = P.lossf = NULL; P.dom = J(k, 1, (0,1000))
    P.gpfeatures = 2; P.gpdepth = 3; P.gppenalty = .01; P.gpmax = 1000
}
void reference()
{
    struct gm_problem scalar P, Q
    struct gm_designs scalar D
    real colvector v, r, c
    real rowvector h, w, uw, s, counts
    real matrix A, F, G
    real scalar at, j, k, f
    string rowvector words, trees, used

    words = ("square","abs","logabs","sqrtabs","neg","add","sub","mul","ratio")
    v = st_data(., "v"); at = 0; counts = (0,0,0,0)
    while (at < rows(v)) {
        j = take(v, at, 1, 1)
        counts[j] = counts[j] + 1
        P = gm_problem()
        if (j == 1) {
            h = take(v, at, 1, 8); k = h[2]
            A = take(v, at, h[1], k+2); w = take(v, at, 1, k+2)
            trees = ("","")
            for (j=1; j<=2; j++) {
                s = take(v, at, 1, take(v, at, 1, 1))
                for (f=1; f<=cols(s); f++) trees[j] = trees[j] + " " +
                    (s[f] < 0 ? words[-s[f]] : (s[f] ? "x"+strofreal(s[f]) : "one"))
                trees[j] = strtrim(trees[j])
            }
            defaults(P, k)
            P.optimizer = "gp"; P.estimand = ("ATT","ATC","ATE")[h[3]+1]
            P.objective = ("smd","pvals","qqmax.max")[h[4]+1]
            P.m = h[5]; P.repl = h[6]; P.ks = 1
            P.x = A[|1,1 \ .,k|]; P.tr = A[.,k+1]; P.ow = A[.,k+2]
            P.b = P.x, P.x[.,1]:*P.x[.,2]
            if (mod(counts[1], 2)) P.maxcache = 0
            gm_setup(P, h[8] ? J(1,k,.8) : J(1,0,.), J(1,k,0), J(0,3,.))
            (void) take(v, at, k, 2)
            f = take(v, at, 1, 1)
            if (gm_gp_design(P, w, trees, Q, uw, used, F) != (f >= 0)) _error(9, "GP feasibility differs")
            if (f >= 0) near(F, take(v, at, h[1], f), 1e-10, "GP features")
            else counts[4] = counts[4] + 1
            s = take(v, at, 1, take(v, at, 1, 1))
            near(gm_gp_score(P, w, trees), s, 1e-4, "GP score")    // R's asymptotic KS is looser
            if (h[4] != 1) near(gm_gp_score(P, w, trees), s, 1e-9, "GP score")
        }
        else if (j == 2) {
            h = take(v, at, 1, 3)
            A = take(v, at, h[1], 3)
            gm_nsga_sort(A, r=., c=.)
            near(r, take(v, at, h[1], 1), 0, "front numbers")
            near(c, take(v, at, h[1], 1), 1e-12, "crowding")
            near(gm_nsga_survivors(A, h[2]), take(v, at, h[2], 1), 0, "survivors")
            r = gm_nsga_pareto(A)
            near(r, take(v, at, take(v, at, 1, 1), 1), 0, "trade-off set")
            near(gm_nsga_choose(A, r, h[3]), take(v, at, 1, 1), 0, "chosen design")
        }
        else {
            h = take(v, at, 1, 3); k = h[2]
            A = take(v, at, h[1], k+1); w = take(v, at, 1, k)
            defaults(P, k)
            P.optimizer = "genetic"; P.estimand = "ATT"; P.objective = "smd"
            P.m = 1; P.repl = P.ks = 0
            P.x = P.b = A[|1,1 \ .,k|]; P.tr = A[.,k+1]; P.ow = J(h[1], 1, 1)
            gm_setup(P, h[3], J(1,k,0), J(0,3,.))
            D.W = J(0,k,.); D.V = J(0,3,.); D.n = J(0,1,.)
            gm_nsga_evaluate(P, w, D)
            near((D.V, D.n), take(v, at, 1, 4), 1e-9, "NSGA-II objectives")
        }
    }
    printf("{txt}%g GP candidates (%g constant), %g sortings, %g designs agree\n", counts[1], counts[4], counts[2], counts[3])
    if (counts[1] < 100 | counts[2] < 50 | counts[3] < 10 | counts[4] < 2) _error(9, "fixture is incomplete")
    G = A
}
reference()
mata drop reference() defaults() near() take()
end
display as result "Search building blocks match the reference."
