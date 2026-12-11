// Exact Reflection-Positive Discrete Synchronous-Layer 4D Pachner Sampler (Spec 49.1 Escape A)
//
// Transfer matrix on closed simplicial 3-spheres:
//   T(Sigma, Sigma') = exp(-0.5*U(Sigma) - 0.5*U(Sigma')) * sum_{commuting disjoint M: Sigma -> Sigma'}
//                      w0^{n_hold(M)} * ra^{n_14(M) + n_41(M)} * rb^{n_23(M) + n_32(M)}
//
// Exact symmetry T(Sigma, Sigma') = T(Sigma', Sigma) holds identically => T^2 >= 0 (exact 2-step OS reflection positivity).
// At w0 = 0 every tetrahedron lives exactly 1 layer (zero layer-lifetime spread; event-count spread <= 0.41 < 0.5).
// Sequential matching over untouched old tetrahedra is an exact 1-to-1 bijection with commuting matchings M,
// giving an exact unbiased Feynman-Kac / SMC sampler with exact telescopic c_old*remOld guiding and synchronized resampling.
//
// Usage: sum44_sync N ra rb w0 P equil_layers log_layers seed outprefix
// env: EPS LAM BETE Q0E BETA RHO HARDMAX NMIN RESAMP HIST COLD
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cmath>
#include <vector>
#include <random>
#include <algorithm>
#include <string>
#include <map>
#include <unordered_set>
using namespace std;

static mt19937_64 rng;
static inline double urand() { return (rng() >> 11) * (1.0 / 9007199254740992.0); }
static inline int irand(int n) { return (int)(urand() * n); }

static inline uint64_t key2(int a, int b) {
    if (a > b) swap(a, b);
    return ((uint64_t)(uint32_t)a << 32) | (uint32_t)b;
}
static inline uint64_t key3(int a, int b, int c) {
    if (a > b) swap(a, b);
    if (b > c) swap(b, c);
    if (a > b) swap(a, b);
    return (uint64_t)(uint32_t)a | ((uint64_t)(uint32_t)b << 21) | ((uint64_t)(uint32_t)c << 42);
}
static inline uint64_t key4(int a, int b, int c, int d) {
    int x[4] = { a, b, c, d };
    if (x[0] > x[1]) swap(x[0], x[1]);
    if (x[2] > x[3]) swap(x[2], x[3]);
    if (x[0] > x[2]) swap(x[0], x[2]);
    if (x[1] > x[3]) swap(x[1], x[3]);
    if (x[1] > x[2]) swap(x[1], x[2]);
    return (uint64_t)(uint16_t)x[0] | ((uint64_t)(uint16_t)x[1] << 16) |
           ((uint64_t)(uint16_t)x[2] << 32) | ((uint64_t)(uint16_t)x[3] << 48);
}

struct Event {
    uint32_t parent;
    uint32_t cr[4];
    uint16_t n0;
    uint16_t n3;
    uint8_t nb;
    int32_t layer;
    int32_t cr_layer[4];
};
static vector<Event> events;
static bool logging = false;
static const uint32_t NONE = 0xffffffffu;

struct Tri {
    int cap, VC;
    vector<int> v, n;
    vector<uint32_t> cr;
    vector<int32_t> cr_layer;
    vector<int> tlist, tpos, tfree;
    vector<int> deg, vtet, vlist, vpos, vfree;
    vector<uint16_t> ed;
    uint32_t last = NONE;
    double S2 = 0, E2 = 0;

    // Synchronous-layer state
    vector<uint32_t> oldStamp;
    uint32_t layerGen = 0;
    vector<int> oldQueue;
    size_t oldPtr = 0;
    int remOld = 0;
    vector<int> pendingDelV;
    unordered_set<uint64_t> forbEdge, forbFace, forbTet;

    int N3() const { return (int)tlist.size(); }
    int N0() const { return (int)vlist.size() - (int)pendingDelV.size(); }
    bool edge(int a, int b) const { return ed[(size_t)a * VC + b] != 0; }
    int eq(int a, int b) const { return ed[(size_t)a * VC + b]; }
    bool isOld(int t) const { return t >= 0 && tpos[t] >= 0 && oldStamp[t] == layerGen; }

    void init(int cap_) {
        cap = cap_; VC = cap / 2 + 64;
        if (VC >= 65536) { fprintf(stderr, "VC exceeds 16-bit key4\n"); exit(4); }
        v.assign(4 * cap, -1); n.assign(4 * cap, -1);
        cr.assign(cap, NONE); cr_layer.assign(cap, -1);
        oldStamp.assign(cap, 0); layerGen = 0;
        tpos.assign(cap, -1); deg.assign(VC, 0); vtet.assign(VC, -1); vpos.assign(VC, -1);
        ed.assign((size_t)VC * VC, 0);
        tlist.clear(); vlist.clear(); tfree.clear(); vfree.clear(); pendingDelV.clear();
        for (int i = cap - 1; i >= 0; --i) tfree.push_back(i);
        for (int i = VC - 1; i >= 0; --i) vfree.push_back(i);
        for (int i = 0; i < 5; ++i) newVertex();
        int T[5];
        for (int i = 0; i < 5; ++i) {
            int vs[4], k = 0;
            for (int j = 0; j < 5; ++j) if (j != i) vs[k++] = j;
            T[i] = newTet(vs, NONE, -1);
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
    void delVertexNow(int p) {
        int pos = vpos[p], q = vlist.back();
        vlist[pos] = q; vpos[q] = pos; vlist.pop_back(); vpos[p] = -1; vfree.push_back(p);
    }
    int newTet(const int* vs, uint32_t ev, int32_t lay) {
        if (tfree.empty()) { fprintf(stderr, "out of tets\n"); exit(4); }
        int t = tfree.back(); tfree.pop_back();
        tpos[t] = (int)tlist.size(); tlist.push_back(t);
        for (int k = 0; k < 4; ++k) {
            v[4 * t + k] = vs[k]; n[4 * t + k] = -1;
            S2 += 2 * deg[vs[k]] + 1; deg[vs[k]]++; vtet[vs[k]] = t;
        }
        for (int k = 0; k < 4; ++k)
            for (int q = k + 1; q < 4; ++q) {
                int a = vs[k], b = vs[q];
                E2 += 2 * ed[(size_t)a * VC + b] + 1;
                ed[(size_t)a * VC + b]++; ed[(size_t)b * VC + a]++;
            }
        cr[t] = ev; cr_layer[t] = lay; oldStamp[t] = 0;
        return t;
    }
    void delTet(int t) {
        for (int k = 0; k < 4; ++k) { S2 -= 2 * deg[v[4 * t + k]] - 1; deg[v[4 * t + k]]--; }
        for (int k = 0; k < 4; ++k)
            for (int q = k + 1; q < 4; ++q) {
                int a = v[4 * t + k], b = v[4 * t + q];
                E2 -= 2 * ed[(size_t)a * VC + b] - 1;
                ed[(size_t)a * VC + b]--; ed[(size_t)b * VC + a]--;
            }
        int pos = tpos[t], q = tlist.back();
        tlist[pos] = q; tpos[q] = pos; tlist.pop_back(); tpos[t] = -1; oldStamp[t] = 0;
        tfree.push_back(t);
    }
    void fixVtet(int p) {
        if (deg[p] <= 0) { vtet[p] = -1; return; }
        if (vtet[p] >= 0 && tpos[vtet[p]] >= 0 && has(vtet[p], p)) return;
        for (int t : tlist) if (has(t, p)) { vtet[p] = t; return; }
        fprintf(stderr, "fixVtet failed\n"); exit(3);
    }
    bool has(int t, int x) const { const int* a = &v[4 * t]; return a[0] == x || a[1] == x || a[2] == x || a[3] == x; }
    int idx(int t, int x) const { const int* a = &v[4 * t]; for (int k = 0; k < 4; ++k) if (a[k] == x) return k; return -1; }

    void startLayer() {
        ++layerGen;
        oldQueue = tlist;
        for (int t : oldQueue) oldStamp[t] = layerGen;
        oldPtr = 0;
        remOld = (int)oldQueue.size();
        forbEdge.clear();
        forbFace.clear();
        forbTet.clear();
        pendingDelV.clear();
    }
    int nextOld() {
        while (oldPtr < oldQueue.size()) {
            int t = oldQueue[oldPtr];
            if (isOld(t)) return t;
            ++oldPtr;
        }
        return -1;
    }
    void endLayer() {
        for (int p : pendingDelV) delVertexNow(p);
        pendingDelV.clear();
        forbEdge.clear();
        forbFace.clear();
        forbTet.clear();
        remOld = 0;
    }
};

static vector<int> stampArr;
static int stampCtr = 0;
static vector<int> stk;

static bool starHas(const Tri& W, int a, int x, int y) {
    ++stampCtr; stk.clear();
    int t0 = W.vtet[a];
    if (t0 < 0 || W.tpos[t0] < 0 || !W.has(t0, a)) {
        for (int t : W.tlist) if (W.has(t, a)) { t0 = t; break; }
    }
    stk.push_back(t0); stampArr[t0] = stampCtr;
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
static inline void sort3(int* a) {
    if (a[0] > a[1]) swap(a[0], a[1]);
    if (a[1] > a[2]) swap(a[1], a[2]);
    if (a[0] > a[1]) swap(a[0], a[1]);
}

static void replaceTets(Tri& W, const int* olds, int nold, int newv[][4], int nnew, int32_t lay) {
    struct Ext { int tri[3]; int nb; };
    Ext ext[16]; int next = 0;
    uint32_t ev = NONE;
    if (logging) {
        Event E; E.parent = W.last; E.nb = (uint8_t)nold; E.layer = lay;
        for (int i = 0; i < 4; ++i) {
            E.cr[i] = i < nold ? W.cr[olds[i]] : NONE;
            E.cr_layer[i] = i < nold ? W.cr_layer[olds[i]] : -1;
        }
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
    int touched[16], ntouched = 0;
    for (int i = 0; i < nold; ++i) {
        for (int k = 0; k < 4; ++k) touched[ntouched++] = W.v[4 * olds[i] + k];
        W.delTet(olds[i]);
    }
    int nt[4];
    for (int i = 0; i < nnew; ++i) nt[i] = W.newTet(newv[i], ev, lay);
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
                    for (int q = 0; q < 4; ++q) {
                        int x = W.v[4 * nb + q];
                        if (x != tri[0] && x != tri[1] && x != tri[2]) W.n[4 * nb + q] = t;
                    }
                    done = true;
                }
            for (int j = 0; j < nnew && !done; ++j) {
                if (j == i) continue;
                int u = nt[j];
                if (W.has(u, tri[0]) && W.has(u, tri[1]) && W.has(u, tri[2])) { W.n[4 * t + k] = u; done = true; }
            }
            if (!done) { fprintf(stderr, "relink failed\n"); exit(2); }
        }
    }
    for (int i = 0; i < ntouched; ++i) W.fixVtet(touched[i]);
    if (logging) { events[ev].n0 = (uint16_t)W.N0(); events[ev].n3 = (uint16_t)W.N3(); W.last = ev; }
}

// ---------------- symmetric model energy U(Sigma) ----------------
// T(Sigma, Sigma') = exp(-0.5*U(Sigma) - 0.5*U(Sigma')) * sum_M w0^{n_hold} ra^{n14+n41} rb^{n23+n32}
static double ra, rb, w0, eps = 0.02, lam0 = 0.0, rho = 0.0, bet2 = 0.0, bete = 0.0, q0e = 5.0;
static double c_old = 0.0;
static int Ntar, Nmin = 5, Nmax = 1 << 20;

static inline double Uval(int n3, int n0, double S2, double E2) {
    double d = n3 - Ntar;
    double u = lam0 * d + 0.5 * eps * d * d - rho * n0 + bet2 * S2;
    if (bete != 0.0) u += bete * (E2 - 12.0 * q0e * n3 + q0e * q0e * (n0 + n3));
    return u;
}
static inline double Ufun(const Tri& W) { return Uval(W.N3(), W.N0(), W.S2, W.E2); }

// Move candidate covering t*
// kind: -1 = hold, 0 = 1->4, 1 = 4->1, 2 = 2->3, 3 = 3->2
struct Choice {
    int kind, nold, nnew, p;
    int olds[4];
    int nv[4][4];
    uint64_t fEdge, fFace, fTet;
    double w, dU;
};

static void enumForTet(const Tri& W, int t, vector<Choice>& out) {
    out.clear();
    int n3 = W.N3(), n0 = W.N0();
    double U0 = Uval(n3, n0, W.S2, W.E2);

    // -1: Hold t (if w0 > 0)
    if (w0 > 0.0) {
        Choice c; c.kind = -1; c.nold = 1; c.nnew = 0; c.p = -1; c.olds[0] = t;
        c.fEdge = 0; c.fFace = 0; c.fTet = 0; c.w = w0; c.dU = 0.0;
        out.push_back(c);
    }

    // 0: 1->4 on t (no tight Nmax clamp mid-layer; Nmax enforced at end-of-layer to preserve exact commutativity)
    if (n3 + 3 < W.cap - 8) {
        int a[4]; for (int k = 0; k < 4; ++k) a[k] = W.v[4 * t + k];
        uint64_t kt = key4(a[0], a[1], a[2], a[3]);
        if (!W.forbTet.count(kt)) {
            double dS2 = 16.0;
            for (int k = 0; k < 4; ++k) dS2 += 4.0 * W.deg[a[k]] + 4.0;
            double dE2 = 36.0;
            for (int k = 0; k < 4; ++k) for (int q = k + 1; q < 4; ++q) dE2 += 2.0 * W.eq(a[k], a[q]) + 1.0;
            Choice c; c.kind = 0; c.nold = 1; c.nnew = 4; c.p = -1; c.olds[0] = t;
            for (int i = 0; i < 4; ++i) { for (int k = 0; k < 4; ++k) c.nv[i][k] = a[k]; c.nv[i][i] = -1; }
            c.fEdge = 0; c.fFace = 0; c.fTet = kt; c.w = ra;
            c.dU = Uval(n3 + 3, n0 + 1, W.S2 + dS2, W.E2 + dE2) - U0;
            out.push_back(c);
        }
    }

    // 1: 4->1 on any degree-4 vertex p of t whose 4 incident tets are all old
    if (n3 - 3 >= 5) {
        for (int iv = 0; iv < 4; ++iv) {
            int p = W.v[4 * t + iv];
            if (W.deg[p] != 4) continue;
            int olds[4]; olds[0] = t; int m = 1;
            for (int k = 0; k < 4; ++k) if (k != iv) olds[m++] = W.n[4 * t + k];
            bool allOld = true;
            for (int i = 1; i < 4; ++i) if (!W.isOld(olds[i])) allOld = false;
            if (!allOld) continue;
            int o0 = W.n[4 * olds[0] + W.idx(olds[0], p)];
            int o1 = W.n[4 * olds[1] + W.idx(olds[1], p)];
            if (o0 == o1) continue;
            int a[4], cidx = 0;
            for (int k = 0; k < 4; ++k) if (k != iv) a[cidx++] = W.v[4 * t + k];
            a[3] = -1;
            for (int i = 1; i < 4; ++i)
                for (int q = 0; q < 4; ++q) {
                    int y = W.v[4 * olds[i] + q];
                    if (y != p && y != a[0] && y != a[1] && y != a[2]) a[3] = y;
                }
            if (a[3] < 0) continue;
            uint64_t kt = key4(a[0], a[1], a[2], a[3]);
            if (W.forbTet.count(kt)) continue;
            double dS2 = -16.0;
            for (int k = 0; k < 4; ++k) dS2 += -4.0 * W.deg[a[k]] + 4.0;
            double dE2 = -36.0;
            for (int k = 0; k < 4; ++k) for (int q = k + 1; q < 4; ++q) dE2 += -2.0 * W.eq(a[k], a[q]) + 1.0;
            Choice c; c.kind = 1; c.nold = 4; c.nnew = 1; c.p = p;
            for (int i = 0; i < 4; ++i) c.olds[i] = olds[i];
            for (int k = 0; k < 4; ++k) c.nv[0][k] = a[k];
            c.fEdge = 0; c.fFace = 0; c.fTet = kt; c.w = ra;
            c.dU = Uval(n3 - 3, n0 - 1, W.S2 + dS2, W.E2 + dE2) - U0;
            out.push_back(c);
        }
    }

    // 2: 2->3 on each of the 4 faces of t whose neighbor u is old
    if (n3 + 1 < W.cap - 8) {
        for (int i = 0; i < 4; ++i) {
            int u = W.n[4 * t + i];
            if (!W.isOld(u)) continue;
            int d = W.v[4 * t + i];
            int f[3], m = 0;
            for (int k = 0; k < 4; ++k) if (k != i) f[m++] = W.v[4 * t + k];
            int e = -1;
            for (int q = 0; q < 4; ++q) {
                int y = W.v[4 * u + q];
                if (y != f[0] && y != f[1] && y != f[2]) e = y;
            }
            if (e == d || W.edge(d, e)) continue;
            uint64_t ke = key2(d, e), kf = key3(f[0], f[1], f[2]);
            if (W.forbEdge.count(ke) || W.forbFace.count(kf)) continue;
            double dS2 = 4.0 * W.deg[d] + 4.0 + 4.0 * W.deg[e] + 4.0;
            double dE2 = 9.0;
            dE2 += (-2.0 * W.eq(f[0], f[1]) + 1.0) + (-2.0 * W.eq(f[1], f[2]) + 1.0) + (-2.0 * W.eq(f[2], f[0]) + 1.0);
            for (int k = 0; k < 3; ++k) dE2 += (2.0 * W.eq(d, f[k]) + 1.0) + (2.0 * W.eq(e, f[k]) + 1.0);
            Choice c; c.kind = 2; c.nold = 2; c.nnew = 3; c.p = -1;
            c.olds[0] = t; c.olds[1] = u;
            int nv[3][4] = { { d, e, f[0], f[1] }, { d, e, f[1], f[2] }, { d, e, f[2], f[0] } };
            for (int a = 0; a < 3; ++a) for (int b = 0; b < 4; ++b) c.nv[a][b] = nv[a][b];
            c.fEdge = ke; c.fFace = kf; c.fTet = 0; c.w = rb;
            c.dU = Uval(n3 + 1, n0, W.S2 + dS2, W.E2 + dE2) - U0;
            out.push_back(c);
        }
    }

    // 3: 3->2 on each of the 6 edges of t with eq == 3 whose 3 incident tets are all old
    if (n3 - 1 >= 5) {
        static const int prs[6][2] = { {0,1},{0,2},{0,3},{1,2},{1,3},{2,3} };
        for (int s = 0; s < 6; ++s) {
            int iu = prs[s][0], iw = prs[s][1], ix = -1, iy = -1;
            for (int k = 0; k < 4; ++k) if (k != iu && k != iw) { if (ix < 0) ix = k; else iy = k; }
            int u = W.v[4 * t + iu], wv = W.v[4 * t + iw];
            if (W.eq(u, wv) != 3) continue;
            int xx = W.v[4 * t + ix], yy = W.v[4 * t + iy];
            int t1 = W.n[4 * t + ix], t2 = W.n[4 * t + iy];
            if (t1 == t2 || !W.isOld(t1) || !W.isOld(t2)) continue;
            if (W.n[4 * t1 + W.idx(t1, yy)] != t2) continue;
            int z = -1;
            for (int q = 0; q < 4; ++q) {
                int y = W.v[4 * t1 + q];
                if (y != u && y != wv && y != yy) z = y;
            }
            if (z < 0 || faceExists(W, xx, yy, z)) continue;
            uint64_t ke = key2(u, wv), kf = key3(xx, yy, z);
            if (W.forbEdge.count(ke) || W.forbFace.count(kf)) continue;
            double dS2 = -4.0 * W.deg[u] + 4.0 - 4.0 * W.deg[wv] + 4.0;
            double dE2 = -9.0;
            dE2 += (2.0 * W.eq(xx, yy) + 1.0) + (2.0 * W.eq(yy, z) + 1.0) + (2.0 * W.eq(z, xx) + 1.0);
            int lk[3] = { xx, yy, z };
            for (int k = 0; k < 3; ++k) dE2 += (-2.0 * W.eq(u, lk[k]) + 1.0) + (-2.0 * W.eq(wv, lk[k]) + 1.0);
            Choice c; c.kind = 3; c.nold = 3; c.nnew = 2; c.p = -1;
            c.olds[0] = t; c.olds[1] = t1; c.olds[2] = t2;
            int nv[2][4] = { { xx, yy, z, u }, { xx, yy, z, wv } };
            for (int a = 0; a < 2; ++a) for (int b = 0; b < 4; ++b) c.nv[a][b] = nv[a][b];
            c.fEdge = ke; c.fFace = kf; c.fTet = 0; c.w = rb;
            c.dU = Uval(n3 - 1, n0, W.S2 + dS2, W.E2 + dE2) - U0;
            out.push_back(c);
        }
    }
}

static long cntKind[5] = { 0, 0, 0, 0, 0 }; // 0..3 = Pachner, 4 = hold
static long dUChecks = 0;

static double applyOneLocalStepLog(Tri& W, int32_t lay) {
    int t = W.nextOld();
    if (t < 0) return 0.0;
    static vector<Choice> ch;
    enumForTet(W, t, ch);
    if (ch.empty()) return -1e300;
    vector<double> lws(ch.size());
    double maxLw = -1e300;
    for (size_t i = 0; i < ch.size(); ++i) {
        lws[i] = log(ch[i].w) - 0.5 * ch[i].dU - c_old * ch[i].nold;
        if (lws[i] > maxLw) maxLw = lws[i];
    }
    double sum = 0.0;
    vector<double> ws(ch.size());
    for (size_t i = 0; i < ch.size(); ++i) {
        ws[i] = exp(lws[i] - maxLw);
        sum += ws[i];
    }
    double logZ = maxLw + log(sum);
    double r = urand() * sum, acc = 0.0;
    size_t pick = 0;
    for (; pick + 1 < ch.size(); ++pick) { acc += ws[pick]; if (acc > r) break; }
    Choice& c = ch[pick];
    double Ubefore = (dUChecks < 5000) ? Ufun(W) : 0.0;
    W.remOld -= c.nold;
    if (c.kind == -1) {
        W.oldStamp[t] = 0;
        cntKind[4]++;
    } else {
        if (c.kind == 0) {
            int p = W.newVertex();
            for (int i = 0; i < 4; ++i) c.nv[i][i] = p;
        }
        if (c.fEdge) W.forbEdge.insert(c.fEdge);
        if (c.fFace) W.forbFace.insert(c.fFace);
        if (c.fTet) W.forbTet.insert(c.fTet);
        replaceTets(W, c.olds, c.nold, c.nv, c.nnew, lay);
        if (c.kind == 1) W.pendingDelV.push_back(c.p);
        cntKind[c.kind]++;
    }
    if (dUChecks < 5000) {
        double dU_actual = Ufun(W) - Ubefore;
        if (fabs(dU_actual - c.dU) > 1e-7) {
            fprintf(stderr, "dU mismatch kind=%d: pred=%.9f actual=%.9f\n", c.kind, c.dU, dU_actual);
            exit(5);
        }
        dUChecks++;
    }
    return logZ;
}

static void check(const Tri& W) {
    for (int t : W.tlist) for (int k = 0; k < 4; ++k) {
        int u = W.n[4 * t + k];
        if (u < 0 || W.tpos[u] < 0 || u == t) { fprintf(stderr, "bad nb\n"); exit(3); }
        int cnt = 0, back = 0;
        for (int q = 0; q < 4; ++q) {
            if (W.has(t, W.v[4 * u + q])) cnt++;
            else if (W.n[4 * u + q] == t) back = 1;
        }
        if (cnt != 3 || !back) { fprintf(stderr, "bad glue\n"); exit(3); }
    }
    vector<int> d(W.VC, 0);
    for (int t : W.tlist) for (int k = 0; k < 4; ++k) d[W.v[4 * t + k]]++;
    double s2 = 0;
    for (int p : W.vlist) {
        if (d[p] != W.deg[p] || (d[p] > 0 && !W.has(W.vtet[p], p))) { fprintf(stderr, "bad deg\n"); exit(3); }
        s2 += (double)d[p] * d[p];
    }
    if (fabs(s2 - W.S2) > 0.5) { fprintf(stderr, "bad S2: %.1f vs %.1f\n", s2, W.S2); exit(3); }
    double e2 = 0;
    for (size_t i = 0; i < W.vlist.size(); ++i)
        for (size_t j = i + 1; j < W.vlist.size(); ++j) {
            int q = W.eq(W.vlist[i], W.vlist[j]);
            e2 += (double)q * q;
        }
    if (fabs(e2 - W.E2) > 0.5) { fprintf(stderr, "bad E2: %.1f vs %.1f\n", e2, W.E2); exit(3); }
}

static void dumpPresent(const Tri& W, FILE* f) {
    fprintf(f, "P %d %d\n", W.N3(), W.N0());
    for (int t : W.tlist)
        fprintf(f, "%d %d %d %d\n", W.tpos[W.n[4 * t]], W.tpos[W.n[4 * t + 1]], W.tpos[W.n[4 * t + 2]], W.tpos[W.n[4 * t + 3]]);
}

static void resamplePop(vector<Tri>& pop, vector<double>& wt, long& copies, long& nres, bool force = false) {
    int P = (int)pop.size();
    double tot = 0, tot2 = 0;
    bool anyZero = false;
    for (int i = 0; i < P; ++i) {
        tot += wt[i]; tot2 += wt[i] * wt[i];
        if (wt[i] <= 0.0) anyZero = true;
    }
    if (tot <= 0.0) { fprintf(stderr, "all walkers died!\n"); exit(9); }
    for (int i = 0; i < P; ++i) wt[i] *= P / tot;
    if (!force && !anyZero && tot * tot / tot2 >= 0.5 * P) return;
    double u = urand(), acc = 0; int total = 0; nres++;
    vector<int> cnt(P, 0);
    for (int i = 0; i < P; ++i) {
        acc += wt[i];
        int c = (int)floor(acc - u + 1.0) - total;
        if (c < 0) c = 0;
        cnt[i] = c; total += c;
    }
    while (total < P) { int i = irand(P); if (wt[i] > 0) { cnt[i]++; total++; } }
    while (total > P) { int i = irand(P); if (cnt[i] > 1) { cnt[i]--; total--; } }
    int src = 0;
    for (int i = 0; i < P; ++i) if (cnt[i] == 0) {
        while (cnt[src] < 2) ++src;
        pop[i] = pop[src]; cnt[src]--; cnt[i] = 1; copies++;
    }
    for (int i = 0; i < P; ++i) wt[i] = 1.0;
}

int main(int argc, char** argv) {
    if (argc < 10) {
        fprintf(stderr, "usage: sum44_sync N ra rb w0 P equil_layers log_layers seed outprefix\n");
        return 1;
    }
    int N = atoi(argv[1]); ra = atof(argv[2]); rb = atof(argv[3]); w0 = atof(argv[4]);
    int P = atoi(argv[5]); int eq = atoi(argv[6]), lg = atoi(argv[7]);
    rng.seed(atoll(argv[8])); string pre = argv[9];

    Ntar = N;
    int cap = max(4 * N + 256, 200);
    Nmax = cap - 16; Nmin = 5;
    bool tune = true, tuneCold = true;
    if (getenv("EPS")) eps = atof(getenv("EPS"));
    if (getenv("LAM")) { lam0 = atof(getenv("LAM")); tune = false; }
    if (getenv("COLD")) { c_old = atof(getenv("COLD")); tuneCold = false; }
    if (getenv("HARDMAX")) Nmax = atoi(getenv("HARDMAX"));
    if (getenv("NMIN")) Nmin = atoi(getenv("NMIN"));
    if (getenv("RHO")) rho = atof(getenv("RHO"));
    if (getenv("BETA")) bet2 = atof(getenv("BETA"));
    if (getenv("BETE")) bete = atof(getenv("BETE"));
    if (getenv("Q0E")) q0e = atof(getenv("Q0E"));
    int resampStride = getenv("RESAMP") ? atoi(getenv("RESAMP")) : 16; // in old tets remaining
    bool hist = getenv("HIST") != nullptr;
    map<string, double> H;

    stampArr.assign(cap, 0);
    Tri W0; W0.init(cap);
    {
        vector<Choice> ch;
        int targetInit = min(N, Nmax);
        while (W0.N3() < targetInit - 2 && W0.N3() + 3 <= Nmax) {
            W0.startLayer();
            int t = W0.tlist[irand(W0.N3())];
            enumForTet(W0, t, ch);
            vector<int> grow;
            for (size_t i = 0; i < ch.size(); ++i)
                if ((ch[i].kind == 0 && W0.N3() + 3 <= Nmax) || (ch[i].kind == 2 && W0.N3() + 1 <= Nmax))
                    grow.push_back((int)i);
            if (grow.empty()) { W0.endLayer(); break; }
            Choice c = ch[grow[irand((int)grow.size())]];
            if (c.kind == 0) { int p = W0.newVertex(); for (int i = 0; i < 4; ++i) c.nv[i][i] = p; }
            replaceTets(W0, c.olds, c.nold, c.nv, c.nnew, -1);
            W0.endLayer();
        }
    }
    check(W0);

    vector<Tri> pop(P, W0);
    vector<double> wt(P, 1.0);
    long copies = 0, nres = 0;
    FILE* fs = fopen((pre + ".series").c_str(), "w");
    FILE* fp = fopen((pre + ".presents").c_str(), "w");

    int totalLayers = eq + lg;
    for (int lay = 0; lay < totalLayers; ++lay) {
        if (lay == eq) {
            logging = !hist;
            if (logging) events.reserve((size_t)P * lg * max(N / 2, 16) + 1024);
            for (auto& w : pop) {
                w.last = NONE;
                fill(w.cr.begin(), w.cr.end(), NONE);
                fill(w.cr_layer.begin(), w.cr_layer.end(), -1);
            }
        }
        // Start synchronous layer: exact telescopic potential c_old * N3(Sigma) cancels -c_old * sum(nold) identically!
        double logZ_layer = 0.0;
        int maxRem0 = 0;
        {
            double maxLog = -1e300;
            vector<double> lws(P);
            for (int i = 0; i < P; ++i) {
                pop[i].startLayer();
                if (pop[i].remOld > maxRem0) maxRem0 = pop[i].remOld;
                lws[i] = log(max(wt[i], 1e-300)) - Ufun(pop[i]) + c_old * pop[i].remOld;
                if (lws[i] > maxLog) maxLog = lws[i];
            }
            double sum = 0.0;
            for (int i = 0; i < P; ++i) { wt[i] = exp(lws[i] - maxLog); sum += wt[i]; }
            logZ_layer += maxLog + log(sum / P);
            for (int i = 0; i < P; ++i) wt[i] *= P / sum;
            resamplePop(pop, wt, copies, nres);
        }

        // Advance all walkers synchronized by remaining old tetrahedra (remOld)
        double logZ_moves_shifted = 0.0;
        int targetRem = maxRem0;
        while (targetRem > 0) {
            targetRem = max(0, targetRem - resampStride);
            double maxLog = -1e300;
            vector<double> lws(P);
            for (int i = 0; i < P; ++i) {
                double lw = log(max(wt[i], 1e-300));
                while (pop[i].remOld > targetRem && pop[i].nextOld() >= 0) {
                    double lZ = applyOneLocalStepLog(pop[i], lay);
                    if (lZ < -1e200) { lw = -1e300; break; }
                    lw += lZ;
                }
                lws[i] = lw;
                if (lw > maxLog) maxLog = lw;
            }
            if (maxLog < -1e200) { fprintf(stderr, "all walkers died mid-layer %d\n", lay); exit(9); }
            double sum = 0.0;
            for (int i = 0; i < P; ++i) {
                wt[i] = (lws[i] > -1e200) ? exp(lws[i] - maxLog) : 0.0;
                sum += wt[i];
            }
            double dlog = maxLog + log(sum / P);
            logZ_layer += dlog;
            logZ_moves_shifted += dlog;
            for (int i = 0; i < P; ++i) wt[i] *= P / sum;
            resamplePop(pop, wt, copies, nres);
        }
        // End-of-layer cleanup and exact hard size constraint [Nmin, Nmax] (commutativity-preserving!)
        {
            double sum = 0.0;
            for (int i = 0; i < P; ++i) {
                pop[i].endLayer();
                int n3 = pop[i].N3();
                if (n3 < Nmin || n3 > Nmax) wt[i] = 0.0;
                sum += wt[i];
            }
            if (sum <= 0.0) { fprintf(stderr, "all walkers outside [Nmin,Nmax] at layer %d\n", lay); exit(9); }
            logZ_layer += log(sum / P);
            for (int i = 0; i < P; ++i) wt[i] *= P / sum;
            resamplePop(pop, wt, copies, nres);
        }

        // Record histogram (exact validation mode)
        if (hist && lay >= eq) {
            for (int i = 0; i < P; ++i) {
                const Tri& w = pop[i];
                vector<int> d;
                for (int p : w.vlist) d.push_back(w.deg[p]);
                sort(d.begin(), d.end());
                string key = to_string(w.N3()) + ":";
                for (int x : d) key += to_string(x) + ",";
                H[key] += wt[i];
            }
        }

        // Compute layer observables
        double s3 = 0, s0 = 0, smax = 0, s4 = 0, ss2 = 0, se2 = 0, sw = 0, sw2 = 0;
        for (int i = 0; i < P; ++i) {
            const Tri& w = pop[i];
            int mx = 0, c4 = 0;
            for (int p : w.vlist) { mx = max(mx, w.deg[p]); if (w.deg[p] == 4) c4++; }
            s3 += wt[i] * w.N3(); s0 += wt[i] * w.N0(); smax += wt[i] * mx;
            s4 += wt[i] * ((double)c4 / w.N0());
            ss2 += wt[i] * w.S2 / w.N3();
            se2 += wt[i] * (w.E2 - 12.0 * q0e * w.N3() + q0e * q0e * (w.N0() + w.N3())) / w.N3();
            sw += wt[i]; sw2 += wt[i] * wt[i];
        }
        double meanN3 = s3 / sw;
        if (tune && lay < eq) lam0 += 0.25 * eps * (meanN3 - N);
        if (tuneCold && lay < eq) {
            // Adjust telescopic guiding potential c_old so mid-layer Z ~ 1 per tet
            double c_obs = c_old + logZ_moves_shifted / max(1.0, meanN3);
            c_old = 0.7 * c_old + 0.3 * c_obs;
        }
        fprintf(fs, "%d %.2f %.2f %.2f %.4f %.3f %.4f %.4f %.5f %.5f %.3f %.4f\n",
                lay, meanN3, s0 / sw, smax / sw, s4 / sw, ss2 / sw,
                (double)copies / P / (lay + 1), lam0, exp(logZ_layer / max(1, N)), logZ_layer, sw * sw / sw2 / P, se2 / sw);
        fflush(fs);
        if (lay % 10 == 0) check(pop[0]);
        if (lay >= eq && (lay - eq) % max(1, lg / 20) == 0) {
            double x = urand() * sw, acc = 0; int j = 0;
            for (; j < P - 1; ++j) { acc += wt[j]; if (acc > x) break; }
            dumpPresent(pop[j], fp);
        }
    }
    fclose(fs); fclose(fp);

    if (hist) {
        FILE* f = fopen((pre + ".hist").c_str(), "w");
        double mxv = 0; for (auto& kv : H) mxv = max(mxv, kv.second);
        for (auto& kv : H) fprintf(f, "%s %.0f\n", kv.first.c_str(), kv.second / mxv * 1e9);
        fclose(f);
        return 0;
    }

    // Trace one ancestral history line
    double sw = 0; for (double w : wt) sw += w;
    double x = urand() * sw, acc = 0; int jl = 0;
    for (; jl < P - 1; ++jl) { acc += wt[jl]; if (acc > x) break; }
    vector<uint32_t> line;
    for (uint32_t e = pop[jl].last; e != NONE; e = events[e].parent) line.push_back(e);
    reverse(line.begin(), line.end());
    vector<uint32_t> where(events.size(), NONE);
    for (size_t i = 0; i < line.size(); ++i) where[line[i]] = (uint32_t)i;

    FILE* fh = fopen((pre + ".history").c_str(), "w");
    fprintf(fh, "%zu\n", line.size());
    double sumL_ev = 0, sumL2_ev = 0, sumL_lay = 0, sumL2_lay = 0; long nL = 0;
    for (size_t i = 0; i < line.size(); ++i) {
        const Event& E = events[line[i]];
        fprintf(fh, "%d %d %d", (int)E.nb, (int)E.n0, (int)E.n3);
        for (int k = 0; k < E.nb; ++k) {
            int c = (E.cr[k] == NONE) ? -1 : (int)where[E.cr[k]];
            fprintf(fh, " %d", c);
            if (c >= 0) {
                double lev = (double)((int)i - c);
                double llay = (double)(E.layer - E.cr_layer[k]);
                sumL_ev += lev; sumL2_ev += lev * lev;
                sumL_lay += llay; sumL2_lay += llay * llay;
                nL++;
            }
        }
        fprintf(fh, "\n");
    }
    fclose(fh);
    double m_ev = nL ? sumL_ev / nL : 0, sd_ev = nL ? sqrt(max(0.0, sumL2_ev / nL - m_ev * m_ev)) : 0;
    double m_lay = nL ? sumL_lay / nL : 0, sd_lay = nL ? sqrt(max(0.0, sumL2_lay / nL - m_lay * m_lay)) : 0;
    fprintf(stderr, "done %s line=%zu moves(14,41,23,32,hold)=(%ld,%ld,%ld,%ld,%ld) resamples=%ld c_old=%.4f | life_ev CV=%.4f life_lay mean=%.3f CV=%.4f\n",
            pre.c_str(), line.size(), cntKind[0], cntKind[1], cntKind[2], cntKind[3], cntKind[4], nres, c_old,
            m_ev > 0 ? sd_ev / m_ev : 0.0, m_lay, m_lay > 0 ? sd_lay / m_lay : 0.0);
    return 0;
}
