// sum45 = sum44 with RCDN=1: weight exp(-KRC*NS*|dRCD|/RCS), dRCD = (RC2+dRC2)/(n+dn) - RC2/n, n = points+relations,
// RC2 = David's path count at cutoff 2 over the whole present; NS = 1.4*N (a fixed size scale). |dRCD| is exactly the same
// for a rewrite and its reverse. Without RCDN it is sum44.
// sum44 = sum43 plus branch-(b) step weights: every rewrite weight times exp(-KRC*|dRC2|/RCS), where dRC2 is the
// exact change of David's path count RC at cutoff 2 (closed forms checked in check_l2.py). KRC=0 gives sum43 exactly.
// Spec 41/43 simulation, second version (replaces sum41/sum42 as sampler).
//
// Matrix: M[j,i] = w_ij / c(j) on closed 3D networks (simplicial 3-spheres).
//   w = ra for 1<->4 (point) rewrites, rb for 2<->3 flips (symmetric).
//   c = (size - rho*points + bet2*S2) * exp(lam0*d + eps*d^2/2), d = size - N.
// Leading right eigenvector v = e^A (39.2).
//
// Differences from sum41:
//  * every round enumerates ALL valid rewrites of the present (exact row), so the walker
//    weight has no sampling noise;
//  * guide psi = exp(sum_points f(deg) + g(d)); guided walk moves i->j with weight
//    w * psi_j / (c_i psi_i); its row sum L_i is the local growth rate. If psi = e^A exactly,
//    L is the same for every present (that is 39.2's condition).
//  * VMC mode fits f and g by maximising the Rayleigh quotient E[L] (a lower bound on the
//    true growth rate), using independent chains reweighted by 1/L.
//  * DMC mode: population with resampling, guided by psi; exact for any psi up to
//    population-size bias, which must be checked by varying P.
//
// Usage: sum43 N ra rb P equil_sweeps log_sweeps seed outprefix
// env: BETE Q0E ETA DBG RHO BETA DMAX EPS LAM HARDMAX HIST VMC=<iters> VSW=<sweeps per iter> THETA=<file in> WIN=<half width of hard size window>
//      INIT=stack|mix  NODMC=1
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

static mt19937_64 rng;
static inline double urand() { return (rng() >> 11) * (1.0 / 9007199254740992.0); }
static inline int irand(int n) { return (int)(urand() * n); }

struct Event { uint32_t parent; uint32_t cr[4]; uint16_t n0; uint16_t n3; uint8_t nb; };
static vector<Event> events;
static bool logging = false;
static const uint32_t NONE = 0xffffffffu;

struct Tri {
    int cap, VC, VW;
    vector<int> v, n;
    vector<uint32_t> cr;
    vector<int> tlist, tpos, tfree;
    vector<int> deg, vtet, vlist, vpos, vfree;
    vector<uint16_t> ed;               // ed[a*VC+b] = number of 4-cliques containing the relation a-b (0: not related)
    uint32_t last = NONE; double S2 = 0, E2 = 0;   // S2 = sum_points deg^2, E2 = sum_relations q^2
    int N3() const { return (int)tlist.size(); }
    int N0() const { return (int)vlist.size(); }
    bool edge(int a, int b) const { return ed[(size_t)a * VC + b] != 0; }
    int eq(int a, int b) const { return ed[(size_t)a * VC + b]; }
    void init(int cap_) {
        cap = cap_; VC = cap / 3 + 16; VW = (VC + 63) / 64;
        v.assign(4 * cap, -1); n.assign(4 * cap, -1); cr.assign(cap, NONE);
        tpos.assign(cap, -1); deg.assign(VC, 0); vtet.assign(VC, -1); vpos.assign(VC, -1);
        ed.assign((size_t)VC * VC, 0);
        tlist.clear(); vlist.clear(); tfree.clear(); vfree.clear();
        for (int i = cap - 1; i >= 0; --i) tfree.push_back(i);
        for (int i = VC - 1; i >= 0; --i) vfree.push_back(i);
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
        if (vfree.empty()) { fprintf(stderr, "out of points\n"); exit(4); }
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
        for (int k = 0; k < 4; ++k) for (int q = k + 1; q < 4; ++q) { int a = vs[k], b = vs[q]; E2 += 2 * ed[(size_t)a * VC + b] + 1; ed[(size_t)a * VC + b]++; ed[(size_t)b * VC + a]++; }
        cr[t] = ev;
        return t;
    }
    void delTet(int t) {
        for (int k = 0; k < 4; ++k) { S2 -= 2 * deg[v[4 * t + k]] - 1; deg[v[4 * t + k]]--; }
        for (int k = 0; k < 4; ++k) for (int q = k + 1; q < 4; ++q) { int a = v[4 * t + k], b = v[4 * t + q]; E2 -= 2 * ed[(size_t)a * VC + b] - 1; ed[(size_t)a * VC + b]--; ed[(size_t)b * VC + a]--; }
        int pos = tpos[t], q = tlist.back();
        tlist[pos] = q; tpos[q] = pos; tlist.pop_back(); tpos[t] = -1; tfree.push_back(t);
    }
    bool has(int t, int x) const { const int* a = &v[4 * t]; return a[0] == x || a[1] == x || a[2] == x || a[3] == x; }
    int idx(int t, int x) const { const int* a = &v[4 * t]; for (int k = 0; k < 4; ++k) if (a[k] == x) return k; return -1; }
};

static vector<int> stampArr; static int stampCtr = 0; static vector<int> stk;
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
static bool faceExists(const Tri& W, int a, int b, int c) {
    if (!W.edge(a, b) || !W.edge(a, c) || !W.edge(b, c)) return false;
    if (W.deg[b] < W.deg[a]) swap(a, b);
    if (W.deg[c] < W.deg[a]) swap(a, c);
    return starHas(W, a, b, c);
}
static inline void sort3(int* a) { if (a[0] > a[1]) swap(a[0], a[1]); if (a[1] > a[2]) swap(a[1], a[2]); if (a[0] > a[1]) swap(a[0], a[1]); }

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

// ---------------- model ----------------
static double ra, rb, rho = 0, bet2 = 0, bete = 0, q0e = 5, eps = 0.02, lam0 = 0; static int Nmin, Nmax, Ntar, dmaxcap = 1 << 30;
// c without the size factor: size - rho*points + bet2*sum_points deg^2 + bete*sum_relations (q - q0e)^2
static inline double c0fun(double n3, double n0, double S2, double E2) { return n3 - rho * n0 + bet2 * S2 + bete * (E2 - 12.0 * q0e * n3 + q0e * q0e * (n0 + n3)); }
static inline double cfull(const Tri& W) { double d = W.N3() - Ntar; return c0fun(W.N3(), W.N0(), W.S2, W.E2) * exp(lam0 * d + 0.5 * eps * d * d); }

// ---------------- guide ----------------
static const int KB = 28, KE = 12, DW = 12, DOFF = KB + 1 + KE, NF = DOFF + 2 * DW + 1;   // features: point-degree bins, S2/100, relation-degree bins, size table
static double th[NF];
static inline int vbin(int deg) { int b = (deg - 4) / 2; return b < KB ? b : KB - 1; }
static inline double fv(int deg) { return deg <= 0 ? 0.0 : th[vbin(deg)] + th[KB] * 0.01 * deg * deg; }
static inline double gd(int d) { int a = d < -DW ? -DW : (d > DW ? DW : d); double ex = abs(d) - DW; return th[DOFF + a + DW] - (ex > 0 ? 0.05 * ex * ex + 0.5 * abs(d - a) : 0.0); }
static inline int ebin(int q) { int b = q - 3; return b < 0 ? 0 : (b < KE ? b : KE - 1); }
static inline double fe(int q) { return q <= 0 ? 0.0 : th[KB + 1 + ebin(q)]; }
static inline double feD(const Tri& W, int a, int b, int dl) { int q = W.eq(a, b); return fe(q + dl) - fe(q); }
static double Aguide(const Tri& W) { double a = gd(W.N3() - Ntar); for (int p : W.vlist) a += fv(W.deg[p]);
    for (int t : W.tlist) for (int k = 0; k < 4; ++k) for (int q = k + 1; q < 4; ++q) { int e = W.eq(W.v[4 * t + k], W.v[4 * t + q]); a += fe(e) / e; }
    return a; }
static void features(const Tri& W, double* O) {
    for (int k = 0; k < NF; ++k) O[k] = 0;
    for (int p : W.vlist) { O[vbin(W.deg[p])] += 1; }
    O[KB] = 0.01 * W.S2;
    for (int t : W.tlist) for (int k = 0; k < 4; ++k) for (int q = k + 1; q < 4; ++q) { int e = W.eq(W.v[4 * t + k], W.v[4 * t + q]); O[KB + 1 + ebin(e)] += 1.0 / e; }
    int d = W.N3() - Ntar; int a = d < -DW ? -DW : (d > DW ? DW : d); O[DOFF + a + DW] = 1;
}

// ---------------- rewrites ----------------
struct Prop { int kind, nold, nnew, p; int olds[4]; int nv[4][4]; int e1, e2; };
static void setProp(Prop& pr, int kind, const int* olds, int nold, int nv[][4], int nnew, int p) {
    pr.kind = kind; pr.nold = nold; pr.nnew = nnew; pr.p = p;
    for (int i = 0; i < nold; ++i) pr.olds[i] = olds[i];
    for (int i = 0; i < nnew; ++i) for (int k = 0; k < 4; ++k) pr.nv[i][k] = nv[i][k];
}
static void applyProp(Tri& W, Prop& pr) {
    if (pr.kind == 0) {
        int p = W.newVertex(); int t = pr.olds[0];
        (void)t;
        for (int i = 0; i < 4; ++i) pr.nv[i][i] = p;
    }
    replaceTets(W, pr.olds, pr.nold, pr.nv, pr.nnew);
    if (pr.kind == 1) W.delVertex(pr.p);
}
// build rewrite (kind, a, b); returns validity. On success *lr = ln(psi_new/psi_old) without the size part.
static bool build(const Tri& W, int kind, int a_, int b_, Prop& pr, double* lr) {
    int n3 = W.N3();
    if (kind == 0) {                                     // 1 -> 4 on tet a_
        if (n3 + 3 > Nmax) return false;
        int t = a_; int a[4]; for (int k = 0; k < 4; ++k) a[k] = W.v[4 * t + k];
        double l = fv(4);
        for (int k = 0; k < 4; ++k) { int d = W.deg[a[k]]; if (d + 2 > dmaxcap) return false; l += fv(d + 2) - fv(d); }
        l += 4 * fe(3); for (int k = 0; k < 4; ++k) for (int q = k + 1; q < 4; ++q) l += feD(W, a[k], a[q], +1);
        int nv[4][4];
        for (int i = 0; i < 4; ++i) { for (int k = 0; k < 4; ++k) nv[i][k] = a[k]; nv[i][i] = -1; }
        int olds[1] = { t };
        setProp(pr, 0, olds, 1, nv, 4, -1); *lr = l;
        return true;
    }
    if (kind == 1) {                                     // 4 -> 1 on point a_
        int p = a_;
        if (W.deg[p] != 4 || n3 - 3 < Nmin) return false;
        int t0 = W.vtet[p]; int olds[4]; olds[0] = t0; int m = 1;
        for (int k = 0; k < 4; ++k) if (W.v[4 * t0 + k] != p) olds[m++] = W.n[4 * t0 + k];
        int a[4]; int ip = W.idx(t0, p); int c = 0;
        for (int k = 0; k < 4; ++k) if (k != ip) a[c++] = W.v[4 * t0 + k];
        a[3] = -1;
        for (int i = 1; i < 4; ++i) for (int q = 0; q < 4; ++q) { int y = W.v[4 * olds[i] + q]; if (y != p && y != a[0] && y != a[1] && y != a[2]) a[3] = y; }
        int o0 = W.n[4 * olds[0] + W.idx(olds[0], p)], o1 = W.n[4 * olds[1] + W.idx(olds[1], p)];
        if (o0 == o1) return false;
        double l = -fv(4);
        for (int k = 0; k < 4; ++k) { int d = W.deg[a[k]]; l += fv(d - 2) - fv(d); }
        l -= 4 * fe(3); for (int k = 0; k < 4; ++k) for (int q = k + 1; q < 4; ++q) l += feD(W, a[k], a[q], -1);
        int nv[1][4] = { { a[0], a[1], a[2], a[3] } };
        setProp(pr, 1, olds, 4, nv, 1, p); *lr = l;
        return true;
    }
    if (kind == 2) {                                     // 2 -> 3 on face b_ of tet a_
        if (n3 + 1 > Nmax) return false;
        int t = a_, i = b_;
        int u = W.n[4 * t + i]; int d = W.v[4 * t + i];
        int f[3], m = 0; for (int k = 0; k < 4; ++k) if (k != i) f[m++] = W.v[4 * t + k];
        int e = -1; for (int q = 0; q < 4; ++q) { int y = W.v[4 * u + q]; if (y != f[0] && y != f[1] && y != f[2]) e = y; }
        if (e == d || W.edge(d, e)) return false;
        int dd = W.deg[d], de = W.deg[e];
        if (dd + 2 > dmaxcap || de + 2 > dmaxcap) return false;
        int nv[3][4] = { { d, e, f[0], f[1] }, { d, e, f[1], f[2] }, { d, e, f[2], f[0] } };
        int olds[2] = { t, u };
        setProp(pr, 2, olds, 2, nv, 3, -1); pr.e1 = d; pr.e2 = e;
        double l = fv(dd + 2) - fv(dd) + fv(de + 2) - fv(de) + fe(3);
        l += feD(W, f[0], f[1], -1) + feD(W, f[1], f[2], -1) + feD(W, f[2], f[0], -1);
        for (int k = 0; k < 3; ++k) l += feD(W, d, f[k], +1) + feD(W, e, f[k], +1);
        *lr = l;
        return true;
    }
    {                                                    // 3 -> 2 on edge slot b_ of tet a_
        if (n3 - 1 < Nmin) return false;
        static const int prs[6][2] = { {0,1},{0,2},{0,3},{1,2},{1,3},{2,3} };
        int t = a_, s = b_;
        int iu = prs[s][0], iw = prs[s][1], ix = -1, iy = -1;
        for (int k = 0; k < 4; ++k) if (k != iu && k != iw) { if (ix < 0) ix = k; else iy = k; }
        int u = W.v[4 * t + iu], w = W.v[4 * t + iw], xx = W.v[4 * t + ix], yy = W.v[4 * t + iy];
        int t1 = W.n[4 * t + ix], t2 = W.n[4 * t + iy];
        if (t1 == t2) return false;
        if (W.n[4 * t1 + W.idx(t1, yy)] != t2) return false;
        int z = -1; for (int q = 0; q < 4; ++q) { int y = W.v[4 * t1 + q]; if (y != u && y != w && y != yy) z = y; }
        if (faceExists(W, xx, yy, z)) return false;
        int nv[2][4] = { { xx, yy, z, u }, { xx, yy, z, w } };
        int olds[3] = { t, t1, t2 };
        setProp(pr, 3, olds, 3, nv, 2, -1); pr.e1 = u; pr.e2 = w;
        int du = W.deg[u], dw = W.deg[w];
        double l = fv(du - 2) - fv(du) + fv(dw - 2) - fv(dw) - fe(3);
        l += feD(W, xx, yy, +1) + feD(W, yy, z, +1) + feD(W, z, xx, +1);
        int lk[3] = { xx, yy, z }; for (int k = 0; k < 3; ++k) l += feD(W, u, lk[k], -1) + feD(W, w, lk[k], -1);
        *lr = l;
        return true;
    }
}

struct Mv { int kind, a, b; double x; };
static vector<Mv> mvs;
static const int DL[4] = { 3, -3, 1, -1 };
// all valid rewrites of W with guided weights x = w * psi_new/psi_old; returns sum x (not yet divided by c)
static double krc = 0, rcs = 4.0;
static vector<uint64_t> nbb; static vector<int> nrel; static int NW = 0;
static void nbinit(const Tri& W) {
    NW = W.VW; nbb.assign((size_t)W.VC * NW, 0); nrel.assign(W.VC, 0);
    for (int a : W.vlist) { for (int b : W.vlist) if (b != a && W.edge(a, b)) nbb[(size_t)a * NW + (b >> 6)] |= 1ULL << (b & 63);
        int c = 0; for (int k = 0; k < NW; ++k) c += __builtin_popcountll(nbb[(size_t)a * NW + k]); nrel[a] = c; }
}
static inline int common(int a, int b) { int c = 0; for (int k = 0; k < NW; ++k) c += __builtin_popcountll(nbb[(size_t)a * NW + k] & nbb[(size_t)b * NW + k]); return c; }
// change of RC (cutoff 2) caused by rewrite pr in W
static double drc2(const Tri& W, const Prop& pr) {
    if (pr.kind == 0) { double s = 0; int t = pr.olds[0]; for (int k = 0; k < 4; ++k) s += nrel[W.v[4 * t + k]] - 3; return s / 4; }
    if (pr.kind == 1) { double s = 0; for (int k = 0; k < 4; ++k) s += nrel[pr.nv[0][k]] - 4; return -s / 4; }
    int a = pr.e1, b = pr.e2, c = common(a, b);
    if (pr.kind == 2) return (nrel[a] + nrel[b] - 3.0 * c) / 4;
    return -(nrel[a] - 1 + nrel[b] - 1 - 3.0 * c) / 4;
}
static bool rcdn = false; static double nsc = 0, rcTot = 0, nTot = 0;
static void rctotal(const Tri& W) { rcTot = 0; for (int a : W.vlist) for (int b : W.vlist) if (a < b && !W.edge(a, b)) rcTot += common(a, b) / 4.0;
    int n1 = 0; for (int a : W.vlist) n1 += nrel[a]; nTot = W.N0() + n1 / 2; }
static const int DN[4] = { 5, -5, 1, -1 };
static inline double fw(const Tri& W, const Prop& pr) {
    if (krc == 0) return 1.0;
    double d = drc2(W, pr);
    if (!rcdn) return exp(-krc * fabs(d) / rcs);
    double dr = (rcTot + d) / (nTot + DN[pr.kind]) - rcTot / nTot;
    return exp(-krc * nsc * fabs(dr) / rcs);
}
static double enumerate(const Tri& W) {
    if (krc != 0) { nbinit(W); if (rcdn) rctotal(W); }
    mvs.clear(); Prop pr; double lr, tot = 0; int d = W.N3() - Ntar; double g0 = gd(d);
    double gk[4]; for (int k = 0; k < 4; ++k) gk[k] = gd(d + DL[k]) - g0;
    static const int prs[6][2] = { {0,1},{0,2},{0,3},{1,2},{1,3},{2,3} };
    for (int t : W.tlist) {
        if (build(W, 0, t, 0, pr, &lr)) { double x = ra * fw(W, pr) * exp(lr + gk[0]); mvs.push_back({ 0, t, 0, x }); tot += x; }
        for (int i = 0; i < 4; ++i) {
            int u = W.n[4 * t + i]; if (u < t) continue;                      // each face once
            if (build(W, 2, t, i, pr, &lr)) { double x = rb * fw(W, pr) * exp(lr + gk[2]); mvs.push_back({ 2, t, i, x }); tot += x; }
        }
        for (int s = 0; s < 6; ++s) {
            int iu = prs[s][0], iw = prs[s][1], ix = -1, iy = -1;
            for (int k = 0; k < 4; ++k) if (k != iu && k != iw) { if (ix < 0) ix = k; else iy = k; }
            int t1 = W.n[4 * t + ix], t2 = W.n[4 * t + iy];
            if (t1 < t || t2 < t) continue;                                   // each edge once (smallest tet)
            if (W.eq(W.v[4 * t + iu], W.v[4 * t + iw]) != 3) continue;
            if (build(W, 3, t, s, pr, &lr)) { double x = rb * fw(W, pr) * exp(lr + gk[3]); mvs.push_back({ 3, t, s, x }); tot += x; }
        }
    }
    for (int p : W.vlist) if (W.deg[p] == 4)
        if (build(W, 1, p, 0, pr, &lr)) { double x = ra * fw(W, pr) * exp(lr + gk[1]); mvs.push_back({ 1, p, 0, x }); tot += x; }
    return tot;
}
static int cntKind[4];
// one guided step; returns L_tot = (sum x)/c + kappa. The walker moves (or stays).
static double kappa = 0;
static double step(Tri& W, double* Lmove = nullptr) {
    double tot = enumerate(W); double c = cfull(W); double L = tot / c; double Lt = L + kappa;
    if (Lmove) *Lmove = L;
    double x = urand() * Lt * c;
    if (x < tot) {
        size_t i = 0; double acc = 0;
        for (; i + 1 < mvs.size(); ++i) { acc += mvs[i].x; if (acc > x) break; }
        Prop pr; double lr; Mv m = mvs[i];
        if (!build(W, m.kind, m.a, m.b, pr, &lr)) { fprintf(stderr, "rebuild failed\n"); exit(5); }
        static bool dbg = getenv("DBG") != nullptr; double a0 = dbg ? Aguide(W) : 0, g0 = gd(W.N3() - Ntar);
        static bool dchk = getenv("DRCCHK") != nullptr; double rcb = 0, want2 = 0;
        if (dchk) { nbinit(W); want2 = drc2(W, pr); for (int a : W.vlist) for (int b : W.vlist) if (a < b && !W.edge(a, b)) rcb += common(a, b) / 4.0; }
        applyProp(W, pr); cntKind[m.kind]++;
        if (dchk) { nbinit(W); double rca = 0; for (int a : W.vlist) for (int b : W.vlist) if (a < b && !W.edge(a, b)) rca += common(a, b) / 4.0;
            if (fabs(rca - rcb - want2) > 1e-9) { fprintf(stderr, "dRC2 mismatch kind %d: %.4f vs %.4f\n", m.kind, rca - rcb, want2); exit(7); } }
        if (dbg) { double a1 = Aguide(W), want = lr + gd(W.N3() - Ntar) - g0; if (fabs(a1 - a0 - want) > 1e-7) { fprintf(stderr, "guide ratio mismatch kind %d: %.9f vs %.9f\n", m.kind, a1 - a0, want); exit(6); } }
    }
    return Lt;
}

static void check(const Tri& W) {
    for (int t : W.tlist) for (int k = 0; k < 4; ++k) {
        int u = W.n[4 * t + k]; if (u < 0 || W.tpos[u] < 0 || u == t) { fprintf(stderr, "bad nb\n"); exit(3); }
        int cnt = 0, back = 0;
        for (int q = 0; q < 4; ++q) { if (W.has(t, W.v[4 * u + q])) cnt++; else if (W.n[4 * u + q] == t) back = 1; }
        if (cnt != 3 || !back) { fprintf(stderr, "bad glue\n"); exit(3); }
    }
    vector<int> d(W.VC, 0); vector<uint64_t> edges;
    for (int t : W.tlist) for (int k = 0; k < 4; ++k) {
        d[W.v[4 * t + k]]++;
        for (int q = k + 1; q < 4; ++q) { int a = W.v[4 * t + k], b = W.v[4 * t + q]; if (a > b) swap(a, b); edges.push_back(((uint64_t)a << 32) | (uint32_t)b); }
    }
    double s2 = 0;
    for (int p : W.vlist) { if (d[p] != W.deg[p] || !W.has(W.vtet[p], p)) { fprintf(stderr, "bad deg\n"); exit(3); } s2 += (double)d[p] * d[p]; }
    if (fabs(s2 - W.S2) > 0.5) { fprintf(stderr, "bad S2\n"); exit(3); }
    sort(edges.begin(), edges.end()); edges.erase(unique(edges.begin(), edges.end()), edges.end());
    if ((int)edges.size() != W.N0() + W.N3()) { fprintf(stderr, "bad euler N1=%zu N0=%d N3=%d\n", edges.size(), W.N0(), W.N3()); exit(3); }
    size_t bits = 0; double e2 = 0, qs = 0; for (uint16_t x : W.ed) { if (x) bits++; e2 += (double)x * x; qs += x; }
    if (bits != 2 * edges.size() || fabs(e2 - 2 * W.E2) > 0.5 || fabs(qs - 12.0 * W.N3()) > 0.5) { fprintf(stderr, "bad relation table\n"); exit(3); }
    for (uint64_t e : edges) if (!W.edge((int)(e >> 32), (int)(e & 0xffffffffu))) { fprintf(stderr, "bad adj\n"); exit(3); }
}
static void dumpPresent(const Tri& W, FILE* f) {
    fprintf(f, "P %d %d\n", W.N3(), W.N0());
    for (int t : W.tlist) fprintf(f, "%d %d %d %d\n", W.tpos[W.n[4 * t]], W.tpos[W.n[4 * t + 1]], W.tpos[W.n[4 * t + 2]], W.tpos[W.n[4 * t + 3]]);
}
// solve (S) x = g, symmetric positive, Gaussian elimination with pivoting
static void solve(vector<double> S, vector<double> g, int n, double* x) {
    for (int i = 0; i < n; ++i) {
        int p = i; for (int r = i + 1; r < n; ++r) if (fabs(S[r * n + i]) > fabs(S[p * n + i])) p = r;
        if (p != i) { for (int c = 0; c < n; ++c) swap(S[i * n + c], S[p * n + c]); swap(g[i], g[p]); }
        double piv = S[i * n + i];
        for (int r = i + 1; r < n; ++r) { double f = S[r * n + i] / piv; if (f == 0) continue; for (int c = i; c < n; ++c) S[r * n + c] -= f * S[i * n + c]; g[r] -= f * g[i]; }
    }
    for (int i = n - 1; i >= 0; --i) { double s = g[i]; for (int c = i + 1; c < n; ++c) s -= S[i * n + c] * x[c]; x[i] = s / S[i * n + i]; }
}
static void obs(const Tri& w, double& mx, double& n4) { int m = 0, c = 0; for (int p : w.vlist) { m = max(m, w.deg[p]); if (w.deg[p] == 4) c++; } mx = m; n4 = (double)c / w.N0(); }

int main(int argc, char** argv) {
    if (argc < 9) { fprintf(stderr, "usage: sum43 N ra rb P equil_sweeps log_sweeps seed outprefix\n"); return 1; }
    int N = atoi(argv[1]); ra = atof(argv[2]); rb = atof(argv[3]); int P = atoi(argv[4]); if (getenv("KRC")) krc = atof(getenv("KRC")); rcdn = getenv("RCDN") != nullptr; nsc = getenv("NS") ? atof(getenv("NS")) : 1.4 * N; if (getenv("RCS")) rcs = atof(getenv("RCS"));
    int eq = atoi(argv[5]), lg = atoi(argv[6]); rng.seed(atoll(argv[7])); string pre = argv[8];
    Ntar = N; int cap = N + 200; Nmax = cap - 8; Nmin = 6; bool tune = true;
    if (getenv("EPS")) eps = atof(getenv("EPS"));
    if (getenv("LAM")) { lam0 = atof(getenv("LAM")); tune = false; }
    if (getenv("HARDMAX")) Nmax = atoi(getenv("HARDMAX"));
    if (getenv("RHO")) rho = atof(getenv("RHO")); if (getenv("BETA")) bet2 = atof(getenv("BETA")); if (getenv("DMAX")) dmaxcap = atoi(getenv("DMAX"));
    if (getenv("BETE")) bete = atof(getenv("BETE")); if (getenv("Q0E")) q0e = atof(getenv("Q0E"));
    bool hist = getenv("HIST") != nullptr; map<string, double> H;
    int vmcIters = getenv("VMC") ? atoi(getenv("VMC")) : 0, vsw = getenv("VSW") ? atoi(getenv("VSW")) : 20;
    string init = getenv("INIT") ? getenv("INIT") : "mix";
    for (int k = 0; k < NF; ++k) th[k] = 0;
    for (int d = -DW; d <= DW; ++d) th[DOFF + d + DW] = -0.03 * d * d;
    // WIN=w: hard size window [N-w, N+w], c = size - rho*points + bet2*S2 with no size-fixing factor, nothing to tune
    if (getenv("WIN")) { int w = atoi(getenv("WIN")); if (w > DW) { fprintf(stderr, "WIN too large\n"); return 1; } Nmin = max(6, N - w); Nmax = N + w; eps = 0; lam0 = 0; tune = false;
        for (int d = -DW; d <= DW; ++d) th[DOFF + d + DW] = abs(d) <= w ? log(sin(M_PI * (d + w + 1.0) / (2.0 * w + 2.0))) : -5.0; }
    if (getenv("THETA")) { FILE* f = fopen(getenv("THETA"), "r"); if (!f) { fprintf(stderr, "no theta file\n"); return 1; } double l; if (fscanf(f, "%lf", &l) == 1 && !getenv("LAM") && !getenv("WIN")) { lam0 = l; } for (int k = 0; k < NF; ++k) if (fscanf(f, "%lf", &th[k]) != 1) { fprintf(stderr, "bad theta\n"); return 1; } fclose(f); }
    stampArr.assign(cap, 0);
    Tri W0; W0.init(cap);
    {   // grow to size N: random valid growth rewrites (stack: point creations only)
        Prop pr; double lr; int sm = Nmax; Nmax = min(Nmax, N + 1);
        while (W0.N3() < N - 2 && W0.N3() + 3 <= Nmax) {
            int t = W0.tlist[irand(W0.N3())];
            if (init == "stack" || urand() < 0.3) { if (build(W0, 0, t, 0, pr, &lr)) applyProp(W0, pr); }
            else { if (build(W0, 2, t, irand(4), pr, &lr)) applyProp(W0, pr); }
        }
        Nmax = sm;
    }
    check(W0);
    kappa = 0.1 * (ra + 4.0 * rb) * W0.N3() / c0fun(W0.N3(), W0.N0(), W0.S2, W0.E2);
    vector<Tri> pop(P, W0); vector<double> wt(P, 1.0); vector<int> cnt(P);
    FILE* fs = fopen((pre + ".series").c_str(), "w");

    // ---------------- VMC: fit the guide ----------------
    if (vmcIters > 0) {
        FILE* fv_ = fopen((pre + ".vmc").c_str(), "w");
        vector<double> O(NF), sO(NF), sOL(NF), sOO((size_t)NF * NF), dth(NF);
        for (int it = 0; it < vmcIters; ++it) {
            double sw = 0, sL = 0, sLL = 0, s3 = 0, s0 = 0, sm = 0, s4 = 0, sE = 0; fill(sO.begin(), sO.end(), 0); fill(sOL.begin(), sOL.end(), 0); fill(sOO.begin(), sOO.end(), 0);
            int stride = max(1, N / 8);
            for (int i = 0; i < P; ++i) for (long r = 0; r < (long)vsw * N; ++r) {
                if (r % stride == 0 && r >= (long)(it == 0 ? vsw * N / 2 : 0)) {
                    double tot = enumerate(pop[i]); double L = tot / cfull(pop[i]); double w = 1.0 / (L + kappa);
                    features(pop[i], O.data());
                    sw += w; sL += w * L; sLL += w * L * L; s3 += w * pop[i].N3(); s0 += w * pop[i].N0();
                    double mx, n4; obs(pop[i], mx, n4); sm += w * mx; s4 += w * n4; sE += w * (pop[i].E2 - 12.0 * q0e * pop[i].N3() + q0e * q0e * (pop[i].N0() + pop[i].N3())) / pop[i].N3();
                    for (int k = 0; k < NF; ++k) { if (O[k] == 0) continue; sO[k] += w * O[k]; sOL[k] += w * O[k] * L; for (int l = 0; l < NF; ++l) sOO[(size_t)k * NF + l] += w * O[k] * O[l]; }
                }
                step(pop[i]);
            }
            double Lm = sL / sw, Lsd = sqrt(max(0.0, sLL / sw - Lm * Lm));
            vector<double> S((size_t)NF * NF), g(NF);
            for (int k = 0; k < NF; ++k) { g[k] = (sOL[k] / sw - sO[k] / sw * Lm) / Lm; for (int l = 0; l < NF; ++l) S[(size_t)k * NF + l] = sOO[(size_t)k * NF + l] / sw - sO[k] / sw * sO[l] / sw; }
            double gnorm = 0; for (int k = 0; k < NF; ++k) if (S[(size_t)k * NF + k] > 0) gnorm += g[k] * g[k] / S[(size_t)k * NF + k];
            for (int k = 0; k < NF; ++k) S[(size_t)k * NF + k] = S[(size_t)k * NF + k] * 1.05 + 1e-3;
            solve(S, g, NF, dth.data());
            double eta = getenv("ETA") ? atof(getenv("ETA")) : 0.5, big = 0; for (int k = 0; k < NF; ++k) big = max(big, fabs(dth[k]) * sqrt(S[(size_t)k * NF + k]));
            if (eta * big > 0.5) eta = 0.5 / big;
            for (int k = 0; k < NF; ++k) th[k] += eta * dth[k];
            if (tune) lam0 += 0.5 * eps * (s3 / sw - N);
            fprintf(fv_, "%d %.6f %.6f %.3f %.3f %.2f %.4f %.4f %.4f %.4f %.4f\n", it, Lm, Lsd / Lm, s3 / sw, s0 / sw, sm / sw, s4 / sw, lam0, sqrt(gnorm), eta, sE / sw); fflush(fv_);
            for (int i = 0; i < P; i += max(1, P / 4)) check(pop[i]);
        }
        fclose(fv_);
        FILE* f = fopen((pre + ".theta").c_str(), "w"); fprintf(f, "%.8f\n", lam0); for (int k = 0; k < NF; ++k) fprintf(f, "%.8f\n", th[k]); fclose(f);
    }
    if (getenv("NODMC")) { FILE* fp = fopen((pre + ".presents").c_str(), "w"); for (int i = 0; i < P; ++i) dumpPresent(pop[i], fp); fclose(fp); return 0; }

    // ---------------- DMC ----------------
    FILE* fp = fopen((pre + ".presents").c_str(), "w");
    long rounds = (long)(eq + lg) * N, logStart = (long)eq * N; long copies = 0, nres = 0; double sLacc = 0, sWacc = 0, lnG = 0; long nG = 0;
    for (int k = 0; k < 4; ++k) cntKind[k] = 0;
    // BLOCK=K: each walker takes K steps in a row between resampling checks (cache-friendly at large N).
    // Weights are still the product of the exact row sums along each walker's path; only the resampling
    // schedule changes, which leaves the method exact as P grows. K must divide N.
    int K = getenv("BLOCK") ? atoi(getenv("BLOCK")) : 1; if (K < 1 || N % K) { fprintf(stderr, "BLOCK must divide N\n"); return 1; }
    for (long r = 0; r < rounds; r += K) {
        if (r == logStart) { logging = !hist; if (logging) events.reserve((size_t)P * lg * N + 16); for (auto& w : pop) { w.last = NONE; fill(w.cr.begin(), w.cr.end(), NONE); } }
        double tot = 0, tot2 = 0, tot0 = 0;
        for (int i = 0; i < P; ++i) { tot0 += wt[i]; for (int k = 0; k < K; ++k) { double Lt = step(pop[i]); sLacc += wt[i] * Lt; sWacc += wt[i]; wt[i] *= Lt; } tot += wt[i]; tot2 += wt[i] * wt[i]; }
        lnG += log(tot / tot0); nG += K;
        for (int i = 0; i < P; ++i) wt[i] *= P / tot;
        if (tot * tot / tot2 < 0.5 * P) {
            double u = urand(), acc = 0; int total = 0; nres++;
            for (int i = 0; i < P; ++i) { acc += wt[i]; int c = (int)floor(acc - u + 1.0) - total; if (c < 0) c = 0; cnt[i] = c; total += c; }
            while (total < P) { int i = irand(P); if (wt[i] > 0) { cnt[i]++; total++; } }
            while (total > P) { int i = irand(P); if (cnt[i] > 1) { cnt[i]--; total--; } }
            int src = 0;
            for (int i = 0; i < P; ++i) if (cnt[i] == 0) { while (cnt[src] < 2) ++src; pop[i] = pop[src]; cnt[src]--; cnt[i] = 1; copies++; }
            for (int i = 0; i < P; ++i) wt[i] = 1.0;
        }
        if (hist && r >= logStart) for (int i = 0; i < P; ++i) { const Tri& w = pop[i]; vector<int> d; for (int p : w.vlist) d.push_back(w.deg[p]); sort(d.begin(), d.end()); string key = to_string(w.N3()) + ":"; for (int x : d) key += to_string(x) + ","; H[key] += wt[i] / cfull(w) * exp(-Aguide(w)); }
        if (r % N == 0) {
            double s3 = 0, s0 = 0, smax = 0, s4 = 0, k = 0, ss2 = 0, k2 = 0, se2 = 0;
            for (int i = 0; i < P; ++i) { const Tri& w = pop[i]; double mx, n4; obs(w, mx, n4);
                s3 += wt[i] * w.N3(); s0 += wt[i] * w.N0(); smax += wt[i] * mx; s4 += wt[i] * n4; k += wt[i]; k2 += wt[i] * wt[i]; ss2 += wt[i] * w.S2 / w.N3(); se2 += wt[i] * (w.E2 - 12.0 * q0e * w.N3() + q0e * q0e * (w.N0() + w.N3())) / w.N3(); }
            if (tune && r < logStart) lam0 += 0.2 * eps * (s3 / k - N);
            // columns: sweep N3 N0 maxdeg frac_deg4 S2/N3 copies_per_walker_per_sweep lam0 growth(mean L) lnG_per_round ESS/P e2 = sum_relations (q-q0e)^2 / N3
            fprintf(fs, "%ld %.2f %.2f %.2f %.4f %.3f %.4f %.4f %.5f %.5f %.3f %.4f\n", r / N, s3 / k, s0 / k, smax / k, s4 / k, ss2 / k, (double)copies / P / (r / N + 1), lam0, sLacc / sWacc, lnG / nG, k * k / k2 / P, se2 / k);
            sLacc = sWacc = 0; lnG = 0; nG = 0;
            fflush(fs);
            if (r % (10L * N) == 0) check(pop[0]);
            if (r >= logStart && (r / N) % 10 == 0) { double x = urand() * P, a = 0; int j = 0; for (; j < P - 1; ++j) { a += wt[j]; if (a > x) break; } dumpPresent(pop[j], fp); }
        }
    }
    fclose(fs); fclose(fp);
    if (hist) { FILE* f = fopen((pre + ".hist").c_str(), "w"); double mxv = 0; for (auto& kv : H) mxv = max(mxv, kv.second); for (auto& kv : H) fprintf(f, "%s %.0f\n", kv.first.c_str(), kv.second / mxv * 1e9); fclose(f); return 0; }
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
    fprintf(stderr, "done %s line=%zu moves %d %d %d %d resamples %ld\n", pre.c_str(), line.size(), cntKind[0], cntKind[1], cntKind[2], cntKind[3], nres);
    return 0;
}
