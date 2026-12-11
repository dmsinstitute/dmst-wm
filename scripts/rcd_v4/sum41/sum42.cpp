// Spec 41 simulation: the 4D history sum of the rule, sampled exactly as a
// branching walk on closed 3D networks (simplicial 3-spheres).
//
// Matrix: M = c^{-1} W on presents with size (number of 4-cliques) in a window,
// c = size, W = step weights: ra for 1<->4 (point) rewrites, rb for 2<->3 flips.
// Walkers converge to the Perron vector e^A (39.2). The ancestral line of the
// surviving population is one long history drawn from the 4D sum (41.3).
//
// Usage: sum41 N ra rb P equil_sweeps log_sweeps seed outprefix
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cmath>
#include <vector>
#include <random>
#include <algorithm>
#include <string>
#include <map>
using namespace std;

#include <csignal>
#include <unistd.h>
static volatile int PH=0; static volatile long RR=0;
static void onalrm(int){ fprintf(stderr,"PHASE %d round %ld\n",PH,RR); _exit(9);}
static mt19937_64 rng;
static inline double urand() { return (rng() >> 11) * (1.0 / 9007199254740992.0); }
static inline int irand(int n) { return (int)(urand() * n); }

struct Event { uint32_t parent; uint32_t cr[4]; uint16_t n0; uint16_t n3; uint8_t nb; };
static vector<Event> events;           // global log (only while logging)
static bool logging = false;
static const uint32_t NONE = 0xffffffffu;

struct Tri {
    int cap;
    vector<int> v, n;                  // 4 per tet: vertices, neighbour opposite each vertex
    vector<uint32_t> cr;               // event that created the tet
    vector<int> tlist, tpos, tfree;
    vector<int> deg, vtet, vlist, vpos, vfree;
    uint32_t last = NONE; double S2 = 0;   // S2 = sum over points of (number of 4-cliques at the point)^2
    int N3() const { return (int)tlist.size(); }
    int N0() const { return (int)vlist.size(); }

    void init(int cap_) {
        cap = cap_;
        v.assign(4 * cap, -1); n.assign(4 * cap, -1); cr.assign(cap, NONE);
        tpos.assign(cap, -1); deg.assign(cap, 0); vtet.assign(cap, -1); vpos.assign(cap, -1);
        tlist.clear(); vlist.clear(); tfree.clear(); vfree.clear();
        tlist.reserve(cap); vlist.reserve(cap); tfree.reserve(cap); vfree.reserve(cap);
        for (int i = cap - 1; i >= 0; --i) { tfree.push_back(i); vfree.push_back(i); }
        // boundary of the 4-simplex: tet i misses vertex i
        for (int i = 0; i < 5; ++i) newVertex();
        int T[5];
        for (int i = 0; i < 5; ++i) {
            int vs[4], k = 0;
            for (int j = 0; j < 5; ++j) if (j != i) vs[k++] = j;
            T[i] = newTet(vs, NONE);
        }
        for (int i = 0; i < 5; ++i)
            for (int k = 0; k < 4; ++k) n[4 * T[i] + k] = T[v[4 * T[i] + k]];
    }
    int newVertex() {
        int p = vfree.back(); vfree.pop_back();
        vpos[p] = (int)vlist.size(); vlist.push_back(p); deg[p] = 0; vtet[p] = -1;
        return p;
    }
    void delVertex(int p) {
        int pos = vpos[p], q = vlist.back();
        vlist[pos] = q; vpos[q] = pos; vlist.pop_back(); vpos[p] = -1; vfree.push_back(p);
    }
    int newTet(const int* vs, uint32_t ev) {
        int t = tfree.back(); tfree.pop_back();
        tpos[t] = (int)tlist.size(); tlist.push_back(t);
        for (int k = 0; k < 4; ++k) { v[4 * t + k] = vs[k]; n[4 * t + k] = -1; S2 += 2 * deg[vs[k]] + 1; deg[vs[k]]++; vtet[vs[k]] = t; }
        cr[t] = ev;
        return t;
    }
    void delTet(int t) {
        for (int k = 0; k < 4; ++k) { S2 -= 2 * deg[v[4 * t + k]] - 1; deg[v[4 * t + k]]--; }
        int pos = tpos[t], q = tlist.back();
        tlist[pos] = q; tpos[q] = pos; tlist.pop_back(); tpos[t] = -1; tfree.push_back(t);
    }
    bool has(int t, int x) const { const int* a = &v[4 * t]; return a[0] == x || a[1] == x || a[2] == x || a[3] == x; }
    int idx(int t, int x) const { const int* a = &v[4 * t]; for (int k = 0; k < 4; ++k) if (a[k] == x) return k; return -1; }
};

static vector<int> stampArr; static int stampCtr = 0; static vector<int> stk;

// does some tet in the star of a contain both x and y (y = -1: just x)?
static bool starHas(const Tri& W, int a, int x, int y) {
    ++stampCtr; stk.clear();
    int t0 = W.vtet[a]; stk.push_back(t0); stampArr[t0] = stampCtr;
    while (!stk.empty()) {
        int t = stk.back(); stk.pop_back();
        if (W.has(t, x) && (y < 0 || W.has(t, y))) return true;
        for (int k = 0; k < 4; ++k) {
            if (W.v[4 * t + k] == a) continue;
            int u = W.n[4 * t + k];
            if (stampArr[u] != stampCtr) { stampArr[u] = stampCtr; stk.push_back(u); }
        }
    }
    return false;
}
static bool edgeExists(const Tri& W, int d, int e) {
    return W.deg[d] <= W.deg[e] ? starHas(W, d, e, -1) : starHas(W, e, d, -1);
}
static bool faceExists(const Tri& W, int a, int b, int c) {
    if (W.deg[b] < W.deg[a]) swap(a, b);
    if (W.deg[c] < W.deg[a]) swap(a, c);
    return starHas(W, a, b, c);
}

static inline void sort3(int* a) { if (a[0] > a[1]) swap(a[0], a[1]); if (a[1] > a[2]) swap(a[1], a[2]); if (a[0] > a[1]) swap(a[0], a[1]); }

// replace old tets by new ones (same boundary), relinking faces by matching vertex triples
static void replaceTets(Tri& W, const int* olds, int nold, int newv[][4], int nnew) {
    struct Ext { int tri[3]; int nb; };
    Ext ext[16]; int next = 0;
    uint32_t ev = NONE;
    if (logging) {
        Event E; E.parent = W.last; E.nb = (uint8_t)nold;
        for (int i = 0; i < 4; ++i) E.cr[i] = i < nold ? W.cr[olds[i]] : NONE;
        E.n0 = 0; E.n3 = 0;
        ev = (uint32_t)events.size(); events.push_back(E);
    }
    for (int i = 0; i < nold; ++i) {
        int o = olds[i];
        for (int k = 0; k < 4; ++k) {
            int nb = W.n[4 * o + k]; bool inside = false;
            for (int j = 0; j < nold; ++j) if (olds[j] == nb) inside = true;
            if (inside) continue;
            Ext& e = ext[next++]; int m = 0;
            for (int q = 0; q < 4; ++q) if (q != k) e.tri[m++] = W.v[4 * o + q];
            sort3(e.tri); e.nb = nb;
        }
    }
    for (int i = 0; i < nold; ++i) W.delTet(olds[i]);
    int nt[4];
    for (int i = 0; i < nnew; ++i) nt[i] = W.newTet(newv[i], ev);
    for (int i = 0; i < nnew; ++i) {
        int t = nt[i];
        for (int k = 0; k < 4; ++k) {
            int tri[3], m = 0;
            for (int q = 0; q < 4; ++q) if (q != k) tri[m++] = W.v[4 * t + q];
            sort3(tri);
            bool done = false;
            for (int e = 0; e < next && !done; ++e)
                if (ext[e].tri[0] == tri[0] && ext[e].tri[1] == tri[1] && ext[e].tri[2] == tri[2]) {
                    int nb = ext[e].nb; W.n[4 * t + k] = nb;
                    for (int q = 0; q < 4; ++q) { int x = W.v[4 * nb + q]; if (x != tri[0] && x != tri[1] && x != tri[2]) W.n[4 * nb + q] = t; }
                    done = true;
                }
            for (int j = 0; j < nnew && !done; ++j) {
                if (j == i) continue; int u = nt[j];
                if (W.has(u, tri[0]) && W.has(u, tri[1]) && W.has(u, tri[2])) { W.n[4 * t + k] = u; done = true; }
            }
            if (!done) { fprintf(stderr, "relink failed\n"); exit(2); }
        }
    }
    if (logging) { events[ev].n0 = (uint16_t)W.N0(); events[ev].n3 = (uint16_t)W.N3(); W.last = ev; }
}

static double ra, rb; static int Nmin, Nmax;
static inline double Mtot(const Tri& W) { return ra * (W.N3() + W.N0()) + 4.0 * rb * W.N3(); }

struct Prop { int kind, nold, nnew, p; int olds[4]; int nv[4][4]; };
static double rho = 0, bet2 = 0, dmaxcap = 1e9;
// c of a present, without the size-fixing factor: size - rho*points + bet2*S2
static inline double cfun(double n3, double n0, double S2) { return n3 - rho * n0 + bet2 * S2; }
// change of S2 under a proposed rewrite; also reports the largest degree a point would get
static double dS2(const Tri& W, const Prop& pr, int& newmax) {
    int vs[8], dl[8], nvs = 0;
    auto add = [&](int x, int s) { for (int i = 0; i < nvs; ++i) if (vs[i] == x) { dl[i] += s; return; } vs[nvs] = x; dl[nvs] = s; nvs++; };
    for (int i = 0; i < pr.nold; ++i) for (int k = 0; k < 4; ++k) add(W.v[4 * pr.olds[i] + k], -1);
    for (int i = 0; i < pr.nnew; ++i) for (int k = 0; k < 4; ++k) add(pr.nv[i][k], +1);
    double d = 0; newmax = 0;
    for (int i = 0; i < nvs; ++i) { int d0 = vs[i] < 0 ? 0 : W.deg[vs[i]]; d += 2.0 * d0 * dl[i] + (double)dl[i] * dl[i]; if (dl[i] > 0 && d0 + dl[i] > newmax) newmax = d0 + dl[i]; }
    return d;
}
static void applyProp(Tri& W, Prop& pr) {
    if (pr.kind == 0) { int p = W.newVertex(); for (int i = 0; i < 4; ++i) pr.nv[i][i] = p; }
    replaceTets(W, pr.olds, pr.nold, pr.nv, pr.nnew);
    if (pr.kind == 1) W.delVertex(pr.p);
}
static void setProp(Prop& pr, int kind, const int* olds, int nold, int nv[][4], int nnew, int p) {
    pr.kind = kind; pr.nold = nold; pr.nnew = nnew; pr.p = p;
    for (int i = 0; i < nold; ++i) pr.olds[i] = olds[i];
    for (int i = 0; i < nnew; ++i) for (int k = 0; k < 4; ++k) pr.nv[i][k] = nv[i][k];
}
// one attempt drawn from the slot weights; returns true if the rewrite is valid (stored in pr, not applied)
static bool propose(const Tri& W, Prop& pr, int type = -1) {
    int n3 = W.N3(), n0 = W.N0();
    double x = urand() * (ra * (n3 + n0) + 4.0 * rb * n3);
    if (type == 0) x = 0.5 * ra * n3; else if (type == 1) x = ra * n3 + 0.5 * ra * n0;
    else if (type == 2) x = ra * (n3 + n0) + rb * n3; else if (type == 3) x = ra * (n3 + n0) + 3.0 * rb * n3;
    if (x < ra * n3) {                                   // 1 -> 4
        if (n3 + 3 > Nmax) return false;
        int t = W.tlist[irand(n3)];
        int a[4]; for (int k = 0; k < 4; ++k) a[k] = W.v[4 * t + k];
        int nv[4][4];
        for (int i = 0; i < 4; ++i) { for (int k = 0; k < 4; ++k) nv[i][k] = a[k]; nv[i][i] = -1; }
        int olds[1] = { t };
        setProp(pr, 0, olds, 1, nv, 4, -1);
        return true;
    }
    x -= ra * n3;
    if (x < ra * n0) {                                   // 4 -> 1
        int p = W.vlist[irand(n0)];
        if (W.deg[p] != 4 || n3 - 3 < Nmin) return false;
        int t0 = W.vtet[p]; int olds[4]; olds[0] = t0; int m = 1;
        for (int k = 0; k < 4; ++k) if (W.v[4 * t0 + k] != p) olds[m++] = W.n[4 * t0 + k];
        int a[4]; int ip = W.idx(t0, p); int c = 0;
        for (int k = 0; k < 4; ++k) if (k != ip) a[c++] = W.v[4 * t0 + k];
        for (int i = 1; i < 4; ++i) for (int q = 0; q < 4; ++q) { int y = W.v[4 * olds[i] + q]; if (y != p && y != a[0] && y != a[1] && y != a[2]) a[3] = y; }
        int o0 = W.n[4 * olds[0] + W.idx(olds[0], p)], o1 = W.n[4 * olds[1] + W.idx(olds[1], p)];
        if (o0 == o1) return false;
        int nv[1][4] = { { a[0], a[1], a[2], a[3] } };
        setProp(pr, 1, olds, 4, nv, 1, p);
        return true;
    }
    x -= ra * n0;
    if (x < 2.0 * rb * n3) {                             // 2 -> 3
        if (n3 + 1 > Nmax) return false;
        int t = W.tlist[irand(n3)], i = irand(4);
        int u = W.n[4 * t + i]; int d = W.v[4 * t + i];
        int f[3], m = 0; for (int k = 0; k < 4; ++k) if (k != i) f[m++] = W.v[4 * t + k];
        int e = -1; for (int q = 0; q < 4; ++q) { int y = W.v[4 * u + q]; if (y != f[0] && y != f[1] && y != f[2]) e = y; }
        if (e == d || edgeExists(W, d, e)) return false;
        int nv[3][4] = { { d, e, f[0], f[1] }, { d, e, f[1], f[2] }, { d, e, f[2], f[0] } };
        int olds[2] = { t, u };
        setProp(pr, 2, olds, 2, nv, 3, -1);
        return true;
    }
    {                                                    // 3 -> 2
        if (n3 - 1 < Nmin) return false;
        static const int prs[6][2] = { {0,1},{0,2},{0,3},{1,2},{1,3},{2,3} };
        int t = W.tlist[irand(n3)], s = irand(6);
        int iu = prs[s][0], iw = prs[s][1], ix = -1, iy = -1;
        for (int k = 0; k < 4; ++k) if (k != iu && k != iw) { if (ix < 0) ix = k; else iy = k; }
        int u = W.v[4 * t + iu], w = W.v[4 * t + iw], xx = W.v[4 * t + ix], yy = W.v[4 * t + iy];
        int t1 = W.n[4 * t + ix], t2 = W.n[4 * t + iy];
        if (t1 == t2) return false;
        if (W.n[4 * t1 + W.idx(t1, yy)] != t2) return false;      // edge degree is not 3
        int z = -1; for (int q = 0; q < 4; ++q) { int y = W.v[4 * t1 + q]; if (y != u && y != w && y != yy) z = y; }
        if (faceExists(W, xx, yy, z)) return false;
        int nv[2][4] = { { xx, yy, z, u }, { xx, yy, z, w } };
        int olds[3] = { t, t1, t2 };
        setProp(pr, 3, olds, 3, nv, 2, -1);
        return true;
    }
}

static bool attempt(Tri& W) { Prop pr; if (!propose(W, pr)) return false; applyProp(W, pr); return true; }

// full consistency check (debug)
static void check(const Tri& W) {
    for (int t : W.tlist) for (int k = 0; k < 4; ++k) {
        int u = W.n[4 * t + k]; if (u < 0 || W.tpos[u] < 0 || u == t) { fprintf(stderr, "bad nb\n"); exit(3); }
        int cnt = 0, back = 0;
        for (int q = 0; q < 4; ++q) { if (W.has(t, W.v[4 * u + q])) cnt++; else if (W.n[4 * u + q] == t) back = 1; }
        if (cnt != 3 || !back) { fprintf(stderr, "bad glue\n"); exit(3); }
    }
    vector<int> d(W.cap, 0); vector<uint64_t> edges;
    for (int t : W.tlist) for (int k = 0; k < 4; ++k) {
        d[W.v[4 * t + k]]++;
        for (int q = k + 1; q < 4; ++q) { int a = W.v[4 * t + k], b = W.v[4 * t + q]; if (a > b) swap(a, b); edges.push_back(((uint64_t)a << 32) | (uint32_t)b); }
    }
    for (int p : W.vlist) if (d[p] != W.deg[p] || !W.has(W.vtet[p], p)) { fprintf(stderr, "bad deg\n"); exit(3); }
    sort(edges.begin(), edges.end()); edges.erase(unique(edges.begin(), edges.end()), edges.end());
    { double s2 = 0; for (int p : W.vlist) s2 += (double)W.deg[p] * W.deg[p]; if (fabs(s2 - W.S2) > 0.5) { fprintf(stderr, "bad S2 %f %f\n", s2, W.S2); exit(3); } }
    if ((int)edges.size() != W.N0() + W.N3()) { fprintf(stderr, "bad euler N1=%zu N0=%d N3=%d\n", edges.size(), W.N0(), W.N3()); exit(3); }
}

static void dumpPresent(const Tri& W, FILE* f) {
    fprintf(f, "P %d %d\n", W.N3(), W.N0());
    for (int t : W.tlist) fprintf(f, "%d %d %d %d\n", W.tpos[W.n[4 * t]], W.tpos[W.n[4 * t + 1]], W.tpos[W.n[4 * t + 2]], W.tpos[W.n[4 * t + 3]]);
}

int main(int argc, char** argv) {
    if (argc < 9) { fprintf(stderr, "usage: sum41 N ra rb P equil_sweeps log_sweeps seed outprefix\n"); return 1; }
    int N = atoi(argv[1]); ra = atof(argv[2]); rb = atof(argv[3]); int P = atoi(argv[4]);
    int eq = atoi(argv[5]), lg = atoi(argv[6]); rng.seed(atoll(argv[7])); string pre = argv[8];
    // soft size control: c = size * exp(lam0*(size-N) + eps*(size-N)^2/2); lam0 tuned during equilibration
    int cap = N + 200; Nmax = cap - 8; Nmin = 6;
    double eps = 0.02, lam0 = 0.0; bool tune = true;
    if (getenv("EPS")) eps = atof(getenv("EPS"));
    if (getenv("LAM")) { lam0 = atof(getenv("LAM")); tune = false; }
    if (getenv("HARDMAX")) Nmax = atoi(getenv("HARDMAX"));
    bool hist = getenv("HIST") != nullptr; map<string, double> H;
    stampArr.assign(cap, 0);
    Tri W0; W0.init(cap);
    // grow: unweighted random rewrites with a drift upward, then mix
    { double sra = ra, srb = rb; int smin = Nmin; ra = 1; rb = 1; Nmin = 6;
      int smax = Nmax; Nmax = N;
      while (W0.N3() < N - 3 && W0.N3() < smax - 3) attempt(W0);
      Nmin = (int)(0.9 * N); for (int i = 0; i < 20 * N; ++i) attempt(W0);
      Nmin = smin; Nmax = smax;
      ra = sra; rb = srb; }
    check(W0);
    vector<Tri> pop(P, W0); vector<double> wt(P, 1.0); vector<int> cnt(P);
    FILE* fs = fopen((pre + ".series").c_str(), "w");
    FILE* fp = fopen((pre + ".presents").c_str(), "w");
    long rounds = (long)(eq + lg) * N, logStart = (long)eq * N;
    double lnZ = 0; long nZ = 1, kills = 0, copies = 0; const int KS[4] = { 2, 24, 6, 16 }; double gam = sqrt(eps / 4.0), sdl = 0, sdl2 = 0; long ndl = 0;
    if (getenv("GAM")) gam = atof(getenv("GAM"));
    if (getenv("RHO")) rho = atof(getenv("RHO")); if (getenv("BETA")) bet2 = atof(getenv("BETA")); if (getenv("DMAX")) dmaxcap = atof(getenv("DMAX"));
    const double kappa = 0.1 * (ra + 4.0 * rb);
    signal(SIGALRM,onalrm); if(getenv("DBG")) alarm(atoi(getenv("DBG")));
    for (long r = 0; r < rounds; ++r) { RR=r; PH=1;
        if (r == logStart) { logging = !hist; if (logging) events.reserve((size_t)P * lg * N + 16); for (auto& w : pop) { w.last = NONE; fill(w.cr.begin(), w.cr.end(), NONE); } }
        double tot = 0, tot2 = 0;
        for (int i = 0; i < P; ++i) {
            // "stay" slot of weight kappa*c: adds kappa to c^{-1}W, same eigenvectors, removes the size-parity period
            double stay = kappa * pop[i].N3(); double m = Mtot(pop[i]) + stay;
            if (urand() * m < stay) wt[i] *= kappa * m / stay;   // prob stay/m, value kappa: exact kappa*identity
            else {
                // KTRY independent slot draws; apply one valid draw chosen uniformly; weight by the valid fraction (unbiased for W)
                // Guiding function psiT = exp(-gam*d^2/2), d = size - N: valid draws are chosen in proportion to
                // q = psiT(d')/psiT(d) / c(d'), and the weight is the mean q (unbiased for psiT * c^{-1}W / psiT).
                // Stratified by rewrite kind: KS[s] draws from kind s, each valid draw carries (m_s / KS[s]) * q.
                Prop pr, best; double sq = 0; int n3 = pop[i].N3(), n0 = pop[i].N0(); double d0 = n3 - N;
                const double ms[4] = { ra * n3, ra * n0, 2.0 * rb * n3, 2.0 * rb * n3 };
                for (int ty = 0; ty < 4; ++ty) for (int k = 0; k < KS[ty]; ++k) if (propose(pop[i], pr, ty)) {
                    int dl = pr.nnew - pr.nold; double d = d0 + dl; int nmx; double ds2 = dS2(pop[i], pr, nmx);
                    if (nmx > dmaxcap) continue;
                    double q = ms[ty] / KS[ty] * exp(-0.5 * gam * (d * d - d0 * d0) - lam0 * d - 0.5 * eps * d * d) / cfun(n3 + dl, n0 + (ty == 0) - (ty == 1), pop[i].S2 + ds2);
                    sq += q; if (urand() * sq < q) best = pr;
                    sdl += dl; sdl2 += dl * dl; ndl++;
                }
                if (sq <= 0) { wt[i] = 0; kills++; }
                else { applyProp(pop[i], best); wt[i] *= sq * m / (m - stay); }
            }
            tot += wt[i]; tot2 += wt[i] * wt[i];
        }
        PH=2;
        for (int i = 0; i < P; ++i) wt[i] *= P / tot;
        if (tot * tot / tot2 < 0.5 * P) {
            // systematic resampling
            double u = urand(), acc = 0; int total = 0;
            for (int i = 0; i < P; ++i) { acc += wt[i]; int c = (int)floor(acc - u + 1.0) - total; if (c < 0) c = 0; cnt[i] = c; total += c; }
            while (total < P) { int i = irand(P); if (wt[i] > 0) { cnt[i]++; total++; } }
            while (total > P) { int i = irand(P); if (cnt[i] > 1) { cnt[i]--; total--; } }
            PH=3; int src = 0;
            for (int i = 0; i < P; ++i) if (cnt[i] == 0) {
                while (cnt[src] < 2) ++src;
                pop[i] = pop[src]; cnt[src]--; cnt[i] = 1; copies++;
            }
            for (int i = 0; i < P; ++i) wt[i] = 1.0;
        }
        if (hist && r >= logStart) for (int i = 0; i < P; ++i) { const Tri& w = pop[i]; vector<int> d; for (int p : w.vlist) d.push_back(w.deg[p]); sort(d.begin(), d.end()); string key = to_string(w.N3()) + ":"; for (int x : d) key += to_string(x) + ","; double dd = w.N3() - N; H[key] += wt[i] * exp(0.5 * gam * dd * dd); }
        PH=4; if (r % N == 0) {
            double s3 = 0, s0 = 0, smax = 0, s4 = 0, k = 0, ss2 = 0;
            for (int i = 0; i < P; ++i) {
                const Tri& w = pop[i]; int mx = 0, n4 = 0;
                for (int p : w.vlist) { mx = max(mx, w.deg[p]); if (w.deg[p] == 4) n4++; }
                s3 += wt[i] * w.N3(); s0 += wt[i] * w.N0(); smax += wt[i] * mx; s4 += wt[i] * n4 / w.N0(); k += wt[i]; ss2 += wt[i] * w.S2 / w.N3();
            }
            if (tune && r < logStart && ndl > 1000) { double mu = sdl / ndl, var = sdl2 / ndl - mu * mu; gam = sqrt(eps / var); sdl = sdl2 = 0; ndl = 0; }
            if (tune && r < logStart) lam0 += 0.2 * eps * (s3 / k - N);
            fprintf(fs, "%ld %.2f %.2f %.2f %.4f %.5f %.4f %.4f\n", r / N, s3 / k, s0 / k, smax / k, s4 / k, ss2 / k, (double)copies / ((double)P * (r + 1)), lam0); if (N > 100 && r % (50L * N) == 0) fprintf(stderr, "%s sweep %ld gam %.4f lam0 %.4f\n", pre.c_str(), r / N, gam, lam0);
            fflush(fs);
            if (r % (10L * N) == 0) check(pop[0]);
            if (r >= logStart && (r / N) % 10 == 0) { double x = urand() * P, a = 0; int j = 0; for (; j < P - 1; ++j) { a += wt[j]; if (a > x) break; } dumpPresent(pop[j], fp); }
        }
    }
    fclose(fs); fclose(fp);
    if (hist) { FILE* f = fopen((pre + ".hist").c_str(), "w"); for (auto& kv : H) fprintf(f, "%s %.0f\n", kv.first.c_str(), kv.second * 1000); fclose(f); }
    // ancestral line of walker 0
    int jl = 0; { double x = urand() * P, a = 0; for (; jl < P - 1; ++jl) { a += wt[jl]; if (a > x) break; } }
    vector<uint32_t> line; for (uint32_t e = pop[jl].last; e != NONE; e = events[e].parent) line.push_back(e);
    reverse(line.begin(), line.end());
    vector<uint32_t> where(events.size(), NONE);
    for (size_t i = 0; i < line.size(); ++i) where[line[i]] = (uint32_t)i;
    FILE* fh = fopen((pre + ".history").c_str(), "w");
    fprintf(fh, "%zu\n", line.size());
    for (size_t i = 0; i < line.size(); ++i) {
        const Event& E = events[line[i]];
        fprintf(fh, "%d %d %d", (int)E.nb, (int)E.n0, (int)E.n3);
        for (int k = 0; k < E.nb; ++k) fprintf(fh, " %d", E.cr[k] == NONE ? -1 : (int)where[E.cr[k]]);
        fprintf(fh, "\n");
    }
    fclose(fh);
    fprintf(stderr, "done %s line=%zu\n", pre.c_str(), line.size());
    return 0;
}
