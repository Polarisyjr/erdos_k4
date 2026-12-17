/* C core for host_tool.py: enumerate true quadrilaterals of a host from its line-meeting
 * structure and emit the crossing-collision graph as a CSR pattern (duplicates = multiplicity).
 *
 * Input: line adjacency in CSR form.  For line i, entries k in [ptr[i], ptr[i+1]):
 *   nbr[k] = a line j != i meeting i,  pt[k] = id of the meeting point,  cid[k] = crossing id of {i,j}.
 *
 * A true quadrilateral (l1,l2,l3,l4): P12,P23,P34,P41 pairwise distinct (adjacent-distinct is
 * enough: P12=P34 would force P23=P12).  Each quadrilateral is found exactly once, with
 * l1 = the smallest of its four line indices, l3 its opposite line, {l2,l4} unordered.
 * It contributes the two edges  c(l1,l2)~c(l3,l4)  and  c(l4,l1)~c(l2,l3).
 *
 * mode 0: count only;   deg[c] += 1 for each edge end at crossing c.
 * mode 1: fill;         indices[fillpos[c]++] = other end   (fillpos initialised to CSR row starts).
 * returns the number of true quadrilaterals.
 *
 * build: gcc -O2 -fopenmp -shared -fPIC -o libquadcore.so quadcore.c
 */
#include <stdint.h>
#include <stdlib.h>

int64_t quad_enum(int32_t n, const int64_t *ptr, const int32_t *nbr, const int32_t *pt,
                  const int32_t *cid, int64_t *deg, int64_t *fillpos, int32_t *indices, int32_t mode)
{
    int64_t nq = 0;
    int64_t cap = 1 << 16, ne = 0;
    int64_t *e12 = malloc(cap * sizeof(int64_t));
    int64_t *e23 = malloc(cap * sizeof(int64_t));
    int64_t *enext = malloc(cap * sizeof(int64_t));
    int64_t *head = malloc((size_t)n * sizeof(int64_t));
    int32_t *touched = malloc((size_t)n * sizeof(int32_t));
    for (int32_t i = 0; i < n; i++) head[i] = -1;

    for (int32_t l1 = 0; l1 < n; l1++) {
        int32_t nt = 0;
        ne = 0;
        for (int64_t k12 = ptr[l1]; k12 < ptr[l1 + 1]; k12++) {
            int32_t l2 = nbr[k12];
            if (l2 < l1) continue;
            int32_t p12 = pt[k12];
            for (int64_t k23 = ptr[l2]; k23 < ptr[l2 + 1]; k23++) {
                int32_t l3 = nbr[k23];
                if (l3 <= l1 || pt[k23] == p12) continue;
                if (ne == cap) {
                    cap *= 2;
                    e12 = realloc(e12, cap * sizeof(int64_t));
                    e23 = realloc(e23, cap * sizeof(int64_t));
                    enext = realloc(enext, cap * sizeof(int64_t));
                }
                if (head[l3] < 0) touched[nt++] = l3;
                e12[ne] = k12; e23[ne] = k23; enext[ne] = head[l3]; head[l3] = ne; ne++;
            }
        }
        for (int32_t t = 0; t < nt; t++) {
            int32_t l3 = touched[t];
            for (int64_t e = head[l3]; e >= 0; e = enext[e]) {
                for (int64_t f = enext[e]; f >= 0; f = enext[f]) {
                    /* e: l2 side, f: l4 side */
                    if (pt[e12[e]] == pt[e12[f]]) continue;   /* P12 == P41 */
                    if (pt[e23[e]] == pt[e23[f]]) continue;   /* P23 == P34 */
                    nq++;
                    int32_t c12 = cid[e12[e]], c23 = cid[e23[e]];
                    int32_t c41 = cid[e12[f]], c34 = cid[e23[f]];
                    if (mode == 0) {
                        deg[c12]++; deg[c34]++; deg[c41]++; deg[c23]++;
                    } else {
                        indices[fillpos[c12]++] = c34;
                        indices[fillpos[c34]++] = c12;
                        indices[fillpos[c41]++] = c23;
                        indices[fillpos[c23]++] = c41;
                    }
                }
            }
            head[l3] = -1;
        }
    }
    free(e12); free(e23); free(enext); free(head); free(touched);
    return nq;
}

/* y = A x for the 0/1 (with multiplicity) CSR pattern */
void pattern_matvec(int64_t nv, const int64_t *indptr, const int32_t *indices, const double *x, double *y)
{
    #pragma omp parallel for schedule(dynamic, 4096)
    for (int64_t i = 0; i < nv; i++) {
        double s = 0.0;
        for (int64_t k = indptr[i]; k < indptr[i + 1]; k++) s += x[indices[k]];
        y[i] = s;
    }
}
