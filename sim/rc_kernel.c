// RC(v) = sum over simple paths v->u (u != v, u not directly linked to v, length L >= 2, L <= X) of 1/L!
// RCD(v) = RC(v) / (points + relations within X steps of v).
// Graph in CSR form: neighbors of node i are idx[ptr[i] .. ptr[i+1]).
#include <stdlib.h>
#include <string.h>

static const int *P, *I;
static char *seen, *direct;
static double total;
static double invf[64];
static int Xmax;

static void dfs(int x, int L) {
    for (int k = P[x]; k < P[x + 1]; k++) {
        int y = I[k];
        if (seen[y]) continue;
        if (L + 1 >= 2 && !direct[y]) total += invf[L + 1];
        if (L + 1 < Xmax) {
            seen[y] = 1;
            dfs(y, L + 1);
            seen[y] = 0;
        }
    }
}

// out[j] = RCD of nodes[j]; also writes RC into rc_out[j]
void rcd_many(int n, const int *ptr, const int *idx, int X, int m, const int *nodes, double *out, double *rc_out) {
    P = ptr; I = idx; Xmax = X;
    invf[0] = 1.0;
    for (int l = 1; l < 64; l++) invf[l] = invf[l - 1] / l;
    seen = calloc(n, 1); direct = calloc(n, 1);
    int *dist = malloc(n * sizeof(int)), *queue = malloc(n * sizeof(int));
    for (int j = 0; j < m; j++) {
        int v = nodes[j];
        for (int k = P[v]; k < P[v + 1]; k++) direct[I[k]] = 1;
        seen[v] = 1; total = 0.0;
        dfs(v, 0);
        seen[v] = 0;
        for (int k = P[v]; k < P[v + 1]; k++) direct[I[k]] = 0;
        // neighborhood: BFS to depth X, count nodes and edges among them
        for (int i = 0; i < n; i++) dist[i] = -1;
        int head = 0, tail = 0; dist[v] = 0; queue[tail++] = v;
        while (head < tail) {
            int x = queue[head++];
            if (dist[x] == X) continue;
            for (int k = P[x]; k < P[x + 1]; k++) if (dist[I[k]] < 0) { dist[I[k]] = dist[x] + 1; queue[tail++] = I[k]; }
        }
        long edges2 = 0;
        for (int h = 0; h < tail; h++) { int x = queue[h]; for (int k = P[x]; k < P[x + 1]; k++) if (dist[I[k]] >= 0) edges2++; }
        double size = tail + edges2 / 2;
        rc_out[j] = total;
        out[j] = total / size;
    }
    free(seen); free(direct); free(dist); free(queue);
}
