#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>
#include <mpi.h>

#include "sz.h"
#include "pagerank-data.h"
#include "pagerank-api.h"

/*
 * Graphe synthetique : anneau + sauts.
 *
 * Chaque noeud i a deux aretes sortantes :
 *   i → (i + 1)       % N   (voisin immediat)
 *   i → (i + skip)    % N   (saut long, avec skip = N / ncpu)
 *
 * Out-degree = 2 pour tous les noeuds, donc in_coeff = 0.5.
 *
 * Avec skip = N/ncpu, les aretes "saut" traversent exactement une
 * frontiere de partition, ce qui garantit que chaque processus communique
 * uniquement avec ses voisins immédiats LEFT et RIGHT.
 *
 * Convention de la partition 1D :
 *   processus p possede les noeuds [p*bloc, (p+1)*bloc)
 *   recv_left  = halo recu de LEFT  = leurs noeuds [ns-h, ns)
 *   recv_right = halo recu de RIGHT = leurs noeuds [ns+n, ns+n+h)
 *
 * Les aretes entrantes de chaque noeud local i (global = ns + i) :
 *   source1 = (ns + i - 1 + N) % N      (anneau)
 *   source2 = (ns + i - skip + N) % N   (saut entrant)
 *
 * On ne garde que les aretes dont la source est locale ou dans le halo
 * adjacent (a distance <= halo_size). Les aretes vers des partitions
 * plus lointaines sont ignorees dans ce prototype.
 */

static void build_graph(int n_global, int n_local, int node_start,
                         int halo_size,
                         int **out_in_ptr, int **out_in_src,
                         double **out_in_coeff, int *out_nnz)
{
    /*
     * Graphe en anneau : noeud g → (g+1)%N (arete sortante).
     * Vue entrante : noeud g recoit de (g-1+N)%N.
     * Out-degree = 1 pour tous → in_coeff = 1.0.
     *
     * Avec la topologie en anneau des processus, le halo LEFT du processus p
     * contient les h derniers noeuds du processus (p-1+ncpu)%ncpu, et le halo
     * RIGHT contient les h premiers noeuds du processus (p+1)%ncpu.
     *
     * Pour gerer le wrap-around de facon transparente, on utilise des indices
     * "etendus" : le halo LEFT de l'anneau peut avoir des indices negatifs
     * (traites modulo N), et le halo RIGHT peut depasser N.
     * La fonction pagerank_update utilise les indices globaux reels (in_src),
     * donc on stocke ici les indices globaux canoniques [0, N).
     *
     * Zones accessibles par la vue locale :
     *   Local     : [ns, ns+n)
     *   Halo LEFT : les h derniers noeuds du voisin gauche
     *               = [(ns - h + N) % N, ns) en arithmetique circulaire
     *   Halo RIGHT: les h premiers noeuds du voisin droit
     *               = [ns+n, (ns+n+h) % N) en arithmetique circulaire
     */
    int N  = n_global;
    int ns = node_start;
    int n  = n_local;
    int h  = halo_size;

    int *in_ptr      = malloc((n + 1) * sizeof(int));
    int *in_src_tmp  = malloc(n * sizeof(int));
    double *in_coeff_tmp = malloc(n * sizeof(double));
    int nnz = 0;

    in_ptr[0] = 0;
    for (int i = 0; i < n; i++) {
        int g   = ns + i;
        int src = (g - 1 + N) % N;   /* unique source entrante dans l'anneau */

        in_src_tmp[nnz]   = src;
        in_coeff_tmp[nnz] = 1.0;     /* out_degree(src) = 1 */
        nnz++;
        in_ptr[i + 1] = in_ptr[i] + 1;
    }

    *out_in_ptr   = in_ptr;
    *out_in_src   = in_src_tmp;
    *out_in_coeff = in_coeff_tmp;
    *out_nnz      = nnz;
}

/* ------------------------------------------------------------------ */

/*
 * rev2 : graphe synthetique non uniforme "en bande".
 *
 * Chaque noeud g a une attractivite a_g tiree d'une loi de Pareto
 * (a_g = u^(-1/alpha), u uniforme sur ]0,1], alpha = PR_ALPHA), plafonnee a h/2.
 * Chaque noeud j a toujours l'arete j -> j+1 (anneau, pas de noeud pendant), et une
 * arete j -> g pour 2 <= g-j <= h (indices modulo N) avec la probabilite
 * p(j,g) = min(1, kavg * a_g / (h * E[a])), E[a] = alpha/(alpha-1).
 * Les tirages sont deterministes (hachage splitmix64 de (j,g)), donc chaque processus
 * reconstruit sans communication les aretes entrantes de ses noeuds et les degres sortants
 * des sources. Toutes les sources d'un noeud sont a distance <= h : la structure de halo
 * 1D du code est respectee. Le degre entrant, donc le rang, est a queue lourde.
 */
#define PR_ALPHA 2.0

static inline unsigned long long splitmix64(unsigned long long x)
{
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}
static inline double hash01(unsigned long long a, unsigned long long b)
{
    unsigned long long v = splitmix64(a * 0x100000001B3ULL + splitmix64(b + 12345));
    return ((v >> 11) + 1.0) * (1.0 / 9007199254740993.0);  /* dans ]0,1[ */
}
static inline double attract(int g, int h)
{
    double u = hash01((unsigned long long)g, 777ULL);
    double a = pow(u, -1.0 / PR_ALPHA);
    double cap = 0.5 * h;
    return a < cap ? a : cap;
}
static inline int has_edge(int j, int g, int N, int h, double kavg)
{
    int dist = (g - j + N) % N;
    if (dist == 1) return 1;
    if (dist < 2 || dist > h) return 0;
    double p = kavg * attract(g, h) / (h * (PR_ALPHA / (PR_ALPHA - 1.0)));
    return hash01((unsigned long long)j, (unsigned long long)g) < p;
}
static int out_degree(int j, int N, int h, double kavg)
{
    int deg = 0;
    for (int dist = 1; dist <= h; dist++)
        deg += has_edge(j, (j + dist) % N, N, h, kavg);
    return deg;
}

static void build_graph_banded(int n_global, int n_local, int node_start,
                               int halo_size, double kavg,
                               int **out_in_ptr, int **out_in_src,
                               double **out_in_coeff, int *out_nnz)
{
    int N = n_global, ns = node_start, n = n_local, h = halo_size;
    int cap = n * 4 + 16, nnz = 0;
    int *in_ptr = malloc((n + 1) * sizeof(int));
    int *in_src = malloc(cap * sizeof(int));
    double *in_coeff = malloc(cap * sizeof(double));
    /* degres sortants des sources possibles : j dans [ns-h, ns+n) modulo N */
    int nsrc = n + h;
    double *invdeg = malloc(nsrc * sizeof(double));
    for (int t = 0; t < nsrc; t++) {
        int j = (ns - h + t + N) % N;
        invdeg[t] = 1.0 / out_degree(j, N, h, kavg);
    }
    in_ptr[0] = 0;
    for (int i = 0; i < n; i++) {
        int g = ns + i;
        for (int dist = h; dist >= 1; dist--) {
            int j = (g - dist + N) % N;
            if (!has_edge(j, g, N, h, kavg)) continue;
            if (nnz == cap) {
                cap *= 2;
                in_src = realloc(in_src, cap * sizeof(int));
                in_coeff = realloc(in_coeff, cap * sizeof(double));
            }
            in_src[nnz] = j;
            in_coeff[nnz] = invdeg[i + h - dist];   /* j = ns - h + (i + h - dist) */
            nnz++;
        }
        in_ptr[i + 1] = nnz;
    }
    free(invdeg);
    *out_in_ptr = in_ptr; *out_in_src = in_src; *out_in_coeff = in_coeff; *out_nnz = nnz;
}

int main(int argc, char **argv)
{
    int rank, ncpu;

    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &ncpu);

    /* Parametres par defaut */
    int    n_global   = 10000;
    int    halo_size  = 20;
    int    async      = 0;
    int    sz         = 0;
    int    n_max      = 500000;
    double tol        = 1e-8;
    double rel_err_sz = 1e-3;   /* borne d'erreur relative SZ (fraction de la valeur) */
    int    graph      = 0;      /* rev2 : 0 = anneau, 1 = graphe en bande non uniforme */
    int    szmode     = 0;      /* rev2 : 0 = REL (etendue des valeurs), 1 = PW_REL (point par point), 2 = ABS */
    double kavg       = 8.0;    /* rev2 : degre sortant moyen du graphe 1 */
    char   dumpname[1024] = ""; /* rev2 : fichier de sortie du vecteur de rang */
    char   initname[1024] = ""; /* rev2 : vecteur initial */

    for (int i = 1; i < argc; i++) {
        /* Les prefixes longs en premier pour eviter les faux positifs */
        if (strncmp(argv[i], "nmax",   4) == 0) { n_max      = atoi(argv[i] + 4); continue; }
        if (strncmp(argv[i], "async",  5) == 0) { async      = atoi(argv[i] + 5); continue; }
        if (strncmp(argv[i], "szerr",  5) == 0) { rel_err_sz = atof(argv[i] + 5); continue; }
        if (strncmp(argv[i], "szmode", 6) == 0) { szmode     = atoi(argv[i] + 6); continue; }
        if (strncmp(argv[i], "graph",  5) == 0) { graph      = atoi(argv[i] + 5); continue; }
        if (strncmp(argv[i], "kavg",   4) == 0) { kavg       = atof(argv[i] + 4); continue; }
        if (strncmp(argv[i], "dump",   4) == 0) { strncpy(dumpname, argv[i] + 4, 1000); continue; }
        if (strncmp(argv[i], "init",   4) == 0) { strncpy(initname, argv[i] + 4, 1000); continue; }
        if (strncmp(argv[i], "szcheck", 7) == 0) { pr_sz_check = atoi(argv[i] + 7); continue; }
        if (strncmp(argv[i], "ssend",   5) == 0) { pr_use_ssend = atoi(argv[i] + 5); continue; }
        if (strncmp(argv[i], "halo",   4) == 0) { halo_size  = atoi(argv[i] + 4); continue; }
        if (strncmp(argv[i], "tol",    3) == 0) { tol        = atof(argv[i] + 3); continue; }
        if (strncmp(argv[i], "sz",     2) == 0) { sz         = atoi(argv[i] + 2); continue; }
        if (strncmp(argv[i], "n",      1) == 0) { n_global   = atoi(argv[i] + 1); continue; }
    }

    /* Initialisation SZ en mode REL : l'erreur est proportionnelle a la valeur.
     * Cela s'adapte automatiquement a la magnitude des rangs (1/N),
     * independamment de N. */
    SZ_Init(NULL);
    if (szmode == 1) {
        confparams_cpr->errorBoundMode   = PW_REL;
        confparams_cpr->pw_relBoundRatio = rel_err_sz;
    } else if (szmode == 2) {
        confparams_cpr->errorBoundMode = ABS;
        confparams_cpr->absErrBound    = rel_err_sz;
    } else {
        confparams_cpr->errorBoundMode = REL;
        confparams_cpr->relBoundRatio  = rel_err_sz;
    }

    if (rank == 0) {
        printf("=== PageRank distribue avec iterations asynchrones + SZ ===\n");
        printf("N=%d  ncpu=%d  halo=%d  async=%d  sz=%d\n",
               n_global, ncpu, halo_size, async, sz);
        printf("tol=%e  nmax=%d  SZ bound=%e (mode %s)  graph=%d kavg=%g\n", tol, n_max, rel_err_sz,
               szmode == 1 ? "PW_REL" : (szmode == 2 ? "ABS" : "REL"), graph, kavg);
    }

    /* Partition locale */
    int bloc       = n_global / ncpu;
    int node_start = rank * bloc;
    int n_local    = (rank == ncpu - 1) ? (n_global - node_start) : bloc;

    /* halo_size doit etre identique sur tous les processus, sinon le voisin
       avec un plus grand halo envoie plus de doubles que le buffer de reception
       du voisin avec un plus petit halo → MPI_ERR_TRUNCATE.
       On clamp donc avec le n_local minimal global. */
    {
        int max_halo_local = n_local / 2;
        int max_halo_global;
        MPI_Allreduce(&max_halo_local, &max_halo_global, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
        if (halo_size > max_halo_global) halo_size = max_halo_global;
        if (halo_size < 1)               halo_size = 1;
    }

    /* Construction du graphe local (anneau pur) */
    int    *in_ptr, *in_src, nnz;
    double *in_coeff;
    if (graph == 1)
        build_graph_banded(n_global, n_local, node_start, halo_size, kavg,
                           &in_ptr, &in_src, &in_coeff, &nnz);
    else
        build_graph(n_global, n_local, node_start, halo_size,
                    &in_ptr, &in_src, &in_coeff, &nnz);
    {
        long nnz_loc = nnz, nnz_tot;
        MPI_Reduce(&nnz_loc, &nnz_tot, 1, MPI_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
        if (rank == 0) printf("Graph : %d nodes, %ld links\n", n_global, nnz_tot);
    }

    /* Initialisation du solveur */
    pagerankData_t _pr, *pr = &_pr;
    pagerankInit(pr, MPI_COMM_WORLD,
                 n_global, halo_size,
                 in_ptr, in_src, in_coeff, nnz,
                 async, sz, 0.85, tol);

    if (initname[0]) assert(pagerankLoad(pr, initname) == 0);

    /* Resolution */
    double tic = MPI_Wtime();
    pagerankSolve(pr, n_max);
    double toc = MPI_Wtime();

    /* Rapport */
    if (rank == 0) {
        printf("--- Resultat ---\n");
        printf("Iterations : %d\n", pr->n_iter);
        printf("Erreur finale (max) : %e\n", pr->final_err);
        printf("Temps ecoule : %.3f s\n", toc - tic);
        if (async)
            printf("Mode : asynchrone\n");
        else
            printf("Mode : synchrone\n");
        if (sz)
            printf("Compression SZ : oui (bound=%e)\n", rel_err_sz);
        else
            printf("Compression SZ : non\n");
    }
    pagerankStats(pr);
    if (dumpname[0]) pagerankDump(pr, dumpname);

    /* Afficher les 5 premiers rangs sur le processus 0 */
    if (rank == 0) {
        printf("--- 5 premiers rangs (processus 0) ---\n");
        for (int i = 0; i < 5 && i < pr->n_local; i++)
            printf("  r[%d] = %.10e\n", pr->node_start + i, pr->r[i]);
    }

    /* Nettoyage */
    pagerankReset(pr);
    free(in_ptr);
    free(in_src);
    free(in_coeff);

    SZ_Finalize();
    MPI_Finalize();
    return 0;
}
