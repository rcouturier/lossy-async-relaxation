#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>
#include <float.h>
#include <mpi.h>

#include "sz.h"
#include "pagerank-data.h"
#include "pagerank-api.h"

/* ================================================================== */
/*  Couche SZ : meme pattern que solver-api.c                         */
/*                                                                     */
/*  L'originalite est ici : la taille du buffer compresse est         */
/*  inconnue du recepteur a l'avance. On resout cela en packant       */
/*  [taille_compresse | octets_compresses] dans un buffer de taille   */
/*  fixe maximale (buf_size), identique des deux cotes.               */
/*                                                                     */
/*  En mode asynchrone, le recepteur poste un MPI_Irecv sur ce        */
/*  buffer fixe, puis MPI_Test en boucle. Quand le flag passe a 1,   */
/*  il depacke et decompresse. Pendant ce temps, il itere avec des    */
/*  donnees potentiellement retardees ET compressees (double source   */
/*  d'approximation dont on etudie l'interaction sur la convergence). */
/* ================================================================== */

/* rev2 : instrumentation SZ et temps de calcul */
double pr_sz_t_comp = 0.0, pr_sz_t_decomp = 0.0, pr_sz_bytes_raw = 0.0, pr_sz_bytes_comp = 0.0, pr_t_compute = 0.0;
long pr_sz_nmsg = 0;
int pr_sz_check = 0;
int pr_use_ssend = 0;        /* rev2 : envois asynchrones en mode synchrone (MPI_Issend) */
static int pr_ssend_now = 0;
double pr_sz_err_max = 0.0;

static void pr_Isend(double *data, int count, int dest, int tag,
                     MPI_Comm comm, MPI_Request *req,
                     char *sbuf, int buf_size, int use_sz)
{
    if (dest == MPI_PROC_NULL) return;

    if (use_sz) {
        size_t outSize;
        int pos = 0;
        size_t r5=0, r4=0, r3=0, r2=0;
        double t0 = MPI_Wtime();
        unsigned char *comp = SZ_compress(SZ_DOUBLE, data, &outSize,
                                          r5, r4, r3, r2, (size_t)count);
        int l1 = (int)outSize;
        pr_sz_t_comp += MPI_Wtime() - t0;
        if (pr_sz_check) {
            double *chk = SZ_decompress(SZ_DOUBLE, comp, outSize, r5, r4, r3, r2, (size_t)count);
            for (int i = 0; i < count; i++) {
                double dd = fabs(chk[i] - data[i]);
                if (dd > pr_sz_err_max) pr_sz_err_max = dd;
            }
            free(chk);
        }
        pr_sz_bytes_raw += (double)count * sizeof(double);
        pr_sz_bytes_comp += (double)l1;
        pr_sz_nmsg++;
        MPI_Pack(&l1,   1,  MPI_INT,  sbuf, buf_size, &pos, comm);
        MPI_Pack(comp, l1,  MPI_CHAR, sbuf, buf_size, &pos, comm);
        free(comp);
        if (pr_ssend_now) MPI_Issend(sbuf, pos, MPI_PACKED, dest, tag, comm, req);
        else              MPI_Isend(sbuf, pos, MPI_PACKED, dest, tag, comm, req);
    } else {
        if (pr_ssend_now) MPI_Issend(data, count, MPI_DOUBLE, dest, tag, comm, req);
        else              MPI_Isend(data, count, MPI_DOUBLE, dest, tag, comm, req);
    }
}

static void pr_Irecv(int count, int source, int tag,
                     MPI_Comm comm, MPI_Request *req,
                     char *rbuf, int buf_size, int use_sz)
{
    if (source == MPI_PROC_NULL) return;

    if (use_sz)
        MPI_Irecv(rbuf, buf_size, MPI_PACKED, source, tag, comm, req);
    else
        MPI_Irecv(rbuf, count,    MPI_DOUBLE, source, tag, comm, req);
}

/*
 * A appeler apres que MPI_Test a retourne flag=1 sur le Irecv correspondant.
 * Depacke la taille, decompresse, copie dans 'out'.
 * En mode non-SZ, rbuf contient deja les doubles : copie directe.
 */
static void pr_decompress(double *out, int count, int source,
                          MPI_Comm comm,
                          char *rbuf, char *tmpbuf, int buf_size, int use_sz)
{
    if (source == MPI_PROC_NULL) return;

    if (use_sz) {
        int l1, pos = 0;
        size_t r5=0, r4=0, r3=0, r2=0, r1=(size_t)count;
        MPI_Unpack(rbuf, buf_size, &pos, &l1, 1,  MPI_INT,  comm);
        MPI_Unpack(rbuf, buf_size, &pos, tmpbuf, l1, MPI_CHAR, comm);
        double t0 = MPI_Wtime();
        double *tmp = SZ_decompress(SZ_DOUBLE, (unsigned char *)tmpbuf,
                                    l1, r5, r4, r3, r2, r1);
        memcpy(out, tmp, count * sizeof(double));
        pr_sz_t_decomp += MPI_Wtime() - t0;
        free(tmp);
    } else {
        memcpy(out, rbuf, count * sizeof(double));
    }
}

/* ================================================================== */
/*  Echange synchrone (mode non-asynchrone et initialisation)         */
/* ================================================================== */

static void sync_exchange(pagerankData_t *pr)
{
    /*
     * On envoie nos halo_size noeuds les plus a gauche au voisin LEFT,
     * et nos halo_size noeuds les plus a droite au voisin RIGHT.
     * On recoit symetriquement.
     *
     * Convention :
     *   send_left  → voisin LEFT  (il stocke dans recv_right)
     *   send_right → voisin RIGHT (il stocke dans recv_left)
     *   recv_left  ← voisin LEFT  (ses noeuds les plus a droite)
     *   recv_right ← voisin RIGHT (ses noeuds les plus a gauche)
     */
    int h = pr->halo_size;

    memcpy(pr->send_left,  pr->r,                     h * sizeof(double));
    memcpy(pr->send_right, pr->r + pr->n_local - h,   h * sizeof(double));

    if (pr->sz) {
        MPI_Request req[4];
        MPI_Status  st[4];
        int nreq = 0;

        if (pr->has[LEFT]) {
            pr_Isend(pr->send_left, h, pr->topo[LEFT], TAG_VEC,
                     pr->comm, &req[nreq++],
                     pr->sbuf[LEFT], pr->buf_size, 1);
            pr_Irecv(h, pr->topo[LEFT], TAG_VEC,
                     pr->comm, &req[nreq++],
                     pr->rbuf[LEFT], pr->buf_size, 1);
        }
        if (pr->has[RIGHT]) {
            pr_Isend(pr->send_right, h, pr->topo[RIGHT], TAG_VEC,
                     pr->comm, &req[nreq++],
                     pr->sbuf[RIGHT], pr->buf_size, 1);
            pr_Irecv(h, pr->topo[RIGHT], TAG_VEC,
                     pr->comm, &req[nreq++],
                     pr->rbuf[RIGHT], pr->buf_size, 1);
        }
        MPI_Waitall(nreq, req, MPI_STATUSES_IGNORE);

        if (pr->has[LEFT])
            pr_decompress(pr->recv_left,  h, pr->topo[LEFT],
                          pr->comm, pr->rbuf[LEFT],  pr->buf[LEFT],
                          pr->buf_size, 1);
        if (pr->has[RIGHT])
            pr_decompress(pr->recv_right, h, pr->topo[RIGHT],
                          pr->comm, pr->rbuf[RIGHT], pr->buf[RIGHT],
                          pr->buf_size, 1);
    } else {
        MPI_Status st;
        /*
         * Sendrecv croise : on envoie a LEFT et on recoit de RIGHT,
         * puis on envoie a RIGHT et on recoit de LEFT.
         */
        MPI_Sendrecv(pr->send_left,  h, MPI_DOUBLE, pr->topo[LEFT],  TAG_VEC,
                     pr->recv_right, h, MPI_DOUBLE, pr->topo[RIGHT], TAG_VEC,
                     pr->comm, &st);
        MPI_Sendrecv(pr->send_right, h, MPI_DOUBLE, pr->topo[RIGHT], TAG_VEC,
                     pr->recv_left,  h, MPI_DOUBLE, pr->topo[LEFT],  TAG_VEC,
                     pr->comm, &st);
    }
}

/* ================================================================== */
/*  Anneau de jetons (identique a solver-api.c : tokenHandle)         */
/*                                                                     */
/*  Le jeton circule de processus en processus et accumule :          */
/*    TOK_CONV : ET logique des convergences locales                  */
/*    TOK_MESS : bilan des messages en transit (nsend - nrecv)        */
/*    TOK_TURN : nombre de tours de l'anneau                          */
/*                                                                     */
/*  Le processus 0 detecte la convergence globale quand :             */
/*    TOK_CONV == 1  ET  TOK_MESS == 0 (pas de message en vol)        */
/*  Il envoie alors un signal STOP a tous les processus.              */
/* ================================================================== */

static void token_handle(pagerankData_t *pr, int start, int loc_conv)
{
    MPI_Status st;
    int i;

    if (!pr->async_flag) return;

    if (start) {
        /* Premiere iteration */
        if (pr->rank == 0) {
            pr->token[TOK_CONV] = loc_conv;
            pr->token[TOK_MESS] = pr->nsend - pr->nrecv;
            pr->token[TOK_TURN] = 0;
            pr->nsend = pr->nrecv = 0;
            for (i = 0; i < TOK_LEN; i++) pr->stopinfo[i] = pr->token[i];
            MPI_Bsend(pr->token, TOK_LEN, MPI_INT, pr->tdst, TAG_TOK, pr->comm);
            MPI_Irecv(pr->token, TOK_LEN, MPI_INT, pr->tsrc, TAG_TOK, pr->comm,
                      &pr->tokRecv);
        } else {
            MPI_Irecv(pr->token, TOK_LEN, MPI_INT, pr->tsrc, TAG_TOK, pr->comm,
                      &pr->tokRecv);
        }
        return;
    }

    /* Iterations suivantes : tester si le jeton est arrive */
    MPI_Test(&pr->tokRecv, &pr->tok_flag, &st);
    if (!pr->tok_flag) return;

    /* Sauvegarder le jeton recu */
    for (i = 0; i < TOK_LEN; i++) pr->stopinfo[i] = pr->token[i];

    if (pr->rank == 0) {
        pr->token[TOK_CONV] = loc_conv;
        pr->token[TOK_TURN]++;
    } else {
        pr->token[TOK_CONV] = pr->token[TOK_CONV] && loc_conv;
    }
    pr->token[TOK_MESS] += (pr->nsend - pr->nrecv);
    pr->nsend = pr->nrecv = 0;

    MPI_Bsend(pr->token, TOK_LEN, MPI_INT, pr->tdst, TAG_TOK, pr->comm);
    MPI_Irecv(pr->token, TOK_LEN, MPI_INT, pr->tsrc, TAG_TOK, pr->comm,
              &pr->tokRecv);
}

static void get_stop_flag(pagerankData_t *pr)
{
    MPI_Status st;
    if (!pr->async_flag) return;

    if (pr->rank == 0) {
        /* Convergence globale = tous localement converges ET pas de message en vol */
        int crit = (pr->stopinfo[TOK_MESS] == 0) && pr->stopinfo[TOK_CONV];
        if (crit) {
            for (int ip = 0; ip < pr->ncpu; ip++)
                MPI_Bsend(&pr->dummy, 1, MPI_CHAR, ip, TAG_STOP, pr->comm);
        }
    }
    MPI_Test(&pr->stopRecv, &pr->stop_flag, &st);
}

/* ================================================================== */
/*  Communication asynchrone                                           */
/* ================================================================== */

/*
 * Poster les Irecv initiaux (appele une fois au demarrage).
 */
static void post_recvs(pagerankData_t *pr)
{
    for (int d = 0; d < N2; d++) {
        if (pr->has[d])
            pr_Irecv(pr->halo_size, pr->topo[d], TAG_VEC,
                     pr->comm, &pr->vecRecv[d],
                     pr->rbuf[d], pr->buf_size, pr->sz);
    }
}

/*
 * Tester les Irecv en cours.
 * Si un message est arrive : decompresser → mettre a jour recv_left/recv_right
 * puis reposter un Irecv pour le prochain message.
 *
 * C'est ici que se manifeste l'asynchronisme avec SZ :
 * entre le moment ou le Irecv est poste et celui ou MPI_Test retourne 1,
 * le processus a realise plusieurs iterations avec des donnees retardees.
 * En plus, ces donnees sont compressees avec perte (absErrBound de SZ).
 */
static void check_recvs(pagerankData_t *pr)
{
    MPI_Status st;
    int flag;

    for (int d = 0; d < N2; d++) {
        if (!pr->has[d]) continue;
        if (pr->vecRecv[d] == MPI_REQUEST_NULL) continue;

        MPI_Test(&pr->vecRecv[d], &flag, &st);
        if (!flag) continue;

        pr->nrecv++;
        double *dst = (d == LEFT) ? pr->recv_left : pr->recv_right;

        /* Sauvegarder les anciennes valeurs pour mesurer le changement */
        memcpy(pr->halo_old, dst, pr->halo_size * sizeof(double));

        pr_decompress(dst, pr->halo_size, pr->topo[d],
                      pr->comm, pr->rbuf[d], pr->buf[d], pr->buf_size, pr->sz);

        /* Max |nouveau - ancien| sur le halo recu */
        for (int k = 0; k < pr->halo_size; k++) {
            double diff = fabs(dst[k] - pr->halo_old[k]);
            if (diff > pr->halo_err) pr->halo_err = diff;
        }

        /* Reposter immediatement pour le prochain message asynchrone */
        pr_Irecv(pr->halo_size, pr->topo[d], TAG_VEC,
                 pr->comm, &pr->vecRecv[d],
                 pr->rbuf[d], pr->buf_size, pr->sz);
    }
}

/*
 * Tester les Isend en cours (pour liberer les sbuf avant reutilisation).
 * En mode ST_REST, on attend la fin du dernier envoi (synchronisation douce).
 */
static void check_sends(pagerankData_t *pr, int force_wait)
{
    MPI_Status st;
    int flag;

    for (int d = 0; d < N2; d++) {
        if (!pr->has[d]) continue;
        if (pr->vecSend[d] == MPI_REQUEST_NULL) continue;

        if (force_wait) {
            MPI_Wait(&pr->vecSend[d], &st);
        } else {
            MPI_Test(&pr->vecSend[d], &flag, &st);
        }
    }
}

/*
 * Packer et envoyer les halos locaux vers les voisins.
 * On ne peut envoyer que si le Isend precedent est termine
 * (sinon sbuf est encore utilise par MPI).
 */
static void pack_and_send(pagerankData_t *pr)
{
    int h = pr->halo_size;
    MPI_Status st;
    int flag;

    memcpy(pr->send_left,  pr->r,             h * sizeof(double));
    memcpy(pr->send_right, pr->r + pr->n_local - h, h * sizeof(double));

    for (int d = 0; d < N2; d++) {
        if (!pr->has[d]) continue;

        /* Verifier que le Isend precedent est termine avant de reutiliser sbuf */
        if (pr->vecSend[d] != MPI_REQUEST_NULL) {
            MPI_Test(&pr->vecSend[d], &flag, &st);
            if (!flag) continue; /* On saute cet envoi si le precedent n'est pas fini */
        }

        double *data = (d == LEFT) ? pr->send_left : pr->send_right;
        pr_ssend_now = pr_use_ssend;
        pr_Isend(data, h, pr->topo[d], TAG_VEC,
                 pr->comm, &pr->vecSend[d],
                 pr->sbuf[d], pr->buf_size, pr->sz);
        pr_ssend_now = 0;
        pr->nsend++;
    }
}

/* ================================================================== */
/*  Iteration PageRank                                                 */
/*                                                                     */
/*  r_i^new = (1-d)/N + d * sum_{j→i} r_j / out_degree(j)           */
/*                                                                     */
/*  in_coeff[e] = 1/out_degree(in_src[e]) est pre-calcule.           */
/*                                                                     */
/*  Pour les noeuds sources distants, on utilise les valeurs de       */
/*  recv_left ou recv_right, qui peuvent etre retardees (async)       */
/*  et/ou compressees avec perte (SZ).                                */
/* ================================================================== */

static double pagerank_update(pagerankData_t *pr, double *r_new)
{
    int    N    = pr->n_global;
    int    n    = pr->n_local;
    int    ns   = pr->node_start;
    int    h    = pr->halo_size;
    double d    = pr->damping;
    double base = (1.0 - d) / N;
    double err  = 0.0;

    for (int i = 0; i < n; i++) {
        double acc = 0.0;

        for (int e = pr->in_ptr[i]; e < pr->in_ptr[i+1]; e++) {
            int    j = pr->in_src[e];   /* noeud source global */
            double rj;

            if (j >= ns && j < ns + n) {
                /* Noeud local */
                rj = pr->r[j - ns];
            } else {
                /*
                 * Noeud distant : on calcule sa position dans le halo LEFT ou RIGHT.
                 *
                 * Avec la topologie en anneau, le voisin LEFT du processus 0 est
                 * le dernier processus. Son halo occupe les h derniers noeuds
                 * globaux, i.e. [N-h, N). En arithmetique circulaire :
                 *   halo LEFT  = noeuds [(ns - h + N) % N, ns)
                 *   halo RIGHT = noeuds [ns+n, (ns+n+h) % N)
                 *
                 * Pour determiner dans quel halo tombe j, on calcule sa "distance"
                 * par rapport aux frontieres locales, modulo N.
                 */
                int dist_left  = (ns - j + N) % N;   /* > 0 si j est a gauche de ns */
                int dist_right = (j - (ns + n) + N) % N; /* > 0 si j est a droite */

                if (dist_left > 0 && dist_left <= h) {
                    /* j est dans le halo LEFT : recv_left[h - dist_left] */
                    rj = pr->recv_left[h - dist_left];
                } else if (dist_right < h) {
                    /* j est dans le halo RIGHT : recv_right[dist_right] */
                    rj = pr->recv_right[dist_right];
                } else {
                    rj = 0.0; /* hors halo : approximation */
                }
            }

            acc += pr->in_coeff[e] * rj;
        }

        r_new[i] = base + d * acc;

        double diff = fabs(r_new[i] - pr->r[i]);
        if (diff > err) err = diff;
    }
    return err;
}

/* ================================================================== */
/*  Nettoyage des requetes asynchrones en fin de calcul               */
/*  (meme logique que asyncFinalize dans solver-api.c)                */
/* ================================================================== */

static void async_finalize(pagerankData_t *pr)
{
    MPI_Status st;
    if (!pr->async_flag) return;

    /* Etape 1 : re-poster les Irecv pour debloquer les annulations */
    MPI_Barrier(pr->comm);
    for (int d = 0; d < N2; d++) {
        if (!pr->has[d]) continue;
        if (pr->vecRecv[d] != MPI_REQUEST_NULL) {
            MPI_Cancel(&pr->vecRecv[d]);
            MPI_Wait(&pr->vecRecv[d], &st);
        }
        pr_Irecv(pr->halo_size, pr->topo[d], TAG_VEC,
                 pr->comm, &pr->vecRecv[d],
                 pr->rbuf[d], pr->buf_size, pr->sz);
    }

    /* Etape 2 : annuler les Isend en attente */
    MPI_Barrier(pr->comm);
    for (int d = 0; d < N2; d++) {
        if (!pr->has[d]) continue;
        if (pr->vecSend[d] != MPI_REQUEST_NULL) {
            int flag;
            MPI_Test(&pr->vecSend[d], &flag, &st);
            if (!flag) {
                printf("WARNING: send cancel (rank=%d, dir=%d)\n", pr->rank, d);
                MPI_Cancel(&pr->vecSend[d]);
                MPI_Wait(&pr->vecSend[d], &st);
            }
        }
    }

    /* Etape 3 : annuler les Irecv repostes */
    MPI_Barrier(pr->comm);
    for (int d = 0; d < N2; d++) {
        if (!pr->has[d]) continue;
        if (pr->vecRecv[d] != MPI_REQUEST_NULL) {
            MPI_Cancel(&pr->vecRecv[d]);
            MPI_Wait(&pr->vecRecv[d], &st);
        }
    }

    /* Etape 4 : annuler le Irecv du jeton */
    MPI_Barrier(pr->comm);
    if (pr->tokRecv != MPI_REQUEST_NULL) {
        MPI_Cancel(&pr->tokRecv);
        MPI_Wait(&pr->tokRecv, &st);
    }
}

/* ================================================================== */
/*  Init / Reset                                                       */
/* ================================================================== */

int pagerankInit(pagerankData_t *pr, MPI_Comm comm,
                 int n_global, int halo_size,
                 int *in_ptr, int *in_src, double *in_coeff, int nnz,
                 int async, int sz, double damping, double tol)
{
    pr->comm      = comm;
    pr->n_global  = n_global;
    pr->halo_size = halo_size;
    pr->damping   = damping;
    pr->tol       = tol;
    pr->sz        = sz;

    MPI_Comm_rank(comm, &pr->rank);
    MPI_Comm_size(comm, &pr->ncpu);

    /* Partition 1D uniforme */
    int bloc       = n_global / pr->ncpu;
    pr->node_start = pr->rank * bloc;
    pr->n_local    = (pr->rank == pr->ncpu - 1)
                     ? (n_global - pr->node_start) : bloc;

    /*
     * Topologie en anneau : chaque processus a toujours un voisin LEFT et RIGHT,
     * y compris les processus aux extremites (wrap-around).
     * Cas ncpu=1 : pas de voisins (toutes les aretes sont locales).
     */
    if (pr->ncpu > 1) {
        pr->topo[LEFT]  = (pr->rank + pr->ncpu - 1) % pr->ncpu;
        pr->topo[RIGHT] = (pr->rank + 1)             % pr->ncpu;
        pr->has[LEFT]   = 1;
        pr->has[RIGHT]  = 1;
    } else {
        pr->topo[LEFT]  = MPI_PROC_NULL;
        pr->topo[RIGHT] = MPI_PROC_NULL;
        pr->has[LEFT]   = 0;
        pr->has[RIGHT]  = 0;
    }

    /* Graphe */
    pr->in_ptr   = in_ptr;
    pr->in_src   = in_src;
    pr->in_coeff = in_coeff;
    pr->nnz      = nnz;

    /*
     * Vecteur de rang : initialisation non-uniforme.
     * Seul le noeud global 0 (sur le processus 0) part avec rang 1.
     * Tous les autres commencent a 0.
     * Cela force de nombreuses iterations avant convergence vers 1/N.
     */
    /*
     * Initialisation non-uniforme : noeud 0 = 1.0, reste = epsilon > 0.
     * On evite les tableaux strictement nuls car SZ compresse les donnees
     * constantes de facon degeneree (version 0.0.0 dans le header).
     */
    pr->r = malloc(pr->n_local * sizeof(double));
    assert(pr->r != NULL);
    for (int i = 0; i < pr->n_local; i++)
        pr->r[i] = 1e-20;
    if (pr->rank == 0 && pr->n_local > 0)
        pr->r[0] = 1.0;

    /* Buffers de bord : meme petit epsilon pour eviter le cas nul dans SZ */
    pr->send_left  = malloc(halo_size * sizeof(double));
    pr->send_right = malloc(halo_size * sizeof(double));
    pr->recv_left  = malloc(halo_size * sizeof(double));
    pr->recv_right = malloc(halo_size * sizeof(double));
    pr->halo_old   = malloc(halo_size * sizeof(double));
    for (int i = 0; i < halo_size; i++)
        pr->send_left[i] = pr->send_right[i] =
        pr->recv_left[i] = pr->recv_right[i] = 1e-20;

    /*
     * Taille max du buffer SZ packe.
     * SZ compresse en general a 1-4 octets/double selon la precision.
     * On alloue 18 octets/double + overhead, comme dans solver-api.c.
     */
    pr->buf_size = 18 * halo_size + 100;
    for (int d = 0; d < N2; d++) {
        pr->sbuf[d] = malloc(pr->buf_size);
        pr->rbuf[d] = malloc(pr->buf_size);
        pr->buf[d]  = malloc(pr->buf_size);
        assert(pr->sbuf[d] && pr->rbuf[d] && pr->buf[d]);
    }

    pr->async_flag = (async && pr->ncpu > 1) ? 1 : 0;

    /* Anneau de jetons */
    pr->tsrc = (pr->rank == 0           ? pr->ncpu - 1 : pr->rank - 1);
    pr->tdst = (pr->rank == pr->ncpu - 1 ? 0            : pr->rank + 1);

    pr->n_iter    = 0;
    pr->final_err = 0.0;

    return 0;
}

int pagerankReset(pagerankData_t *pr)
{
    MPI_Barrier(pr->comm);
    free(pr->r);
    free(pr->send_left);  free(pr->send_right);
    free(pr->recv_left);  free(pr->recv_right);  free(pr->halo_old);
    for (int d = 0; d < N2; d++) {
        free(pr->sbuf[d]);
        free(pr->rbuf[d]);
        free(pr->buf[d]);
    }
    return 0;
}

/* ================================================================== */
/*  Boucle principale de resolution                                   */
/*                                                                     */
/*  Mode synchrone  : echange → iteration → Allreduce → test arret  */
/*  Mode asynchrone : check_recvs → iteration → pack_and_send        */
/*                    → automate d'etat → anneau de jetons           */
/* ================================================================== */

int pagerankSolve(pagerankData_t *pr, int n_max)
{
    double err_loc, err_glob;
    int iter = 0;

    double *r_new = malloc(pr->n_local * sizeof(double));
    assert(r_new != NULL);

    /*
     * Buffer Bsend pour les messages de jeton (token + STOP).
     * Taille : quelques messages entiers + overhead MPI.
     */
    int    bsend_sz  = (TOK_LEN * sizeof(int) + MPI_BSEND_OVERHEAD) * 4
                     + (sizeof(char) + MPI_BSEND_OVERHEAD) * (pr->ncpu + 1)
                     + 1024;
    char  *bsend_buf = malloc(bsend_sz);
    MPI_Buffer_attach(bsend_buf, bsend_sz);

    /* ---- Initialisation asynchrone ---- */
    if (pr->async_flag) {
        pr->state    = ST_WORK;
        pr->nsend    = pr->nrecv = 0;
        pr->halo_err = 0.0;
        pr->tok_flag = pr->stop_flag = 0;
        for (int i = 0; i < TOK_LEN; i++)
            pr->token[i] = pr->stopinfo[i] = 0;
        pr->tokRecv  = MPI_REQUEST_NULL;
        pr->stopRecv = MPI_REQUEST_NULL;
        for (int d = 0; d < N2; d++)
            pr->vecSend[d] = pr->vecRecv[d] = MPI_REQUEST_NULL;

        /* Le processus 0 enverra le signal STOP ; tous ecoutent */
        MPI_Irecv(&pr->dummy, 1, MPI_CHAR, 0, TAG_STOP, pr->comm,
                  &pr->stopRecv);

        /*
         * Premiere iteration synchrone : alimente recv_left et recv_right
         * avec des valeurs coherentes avant de lancer l'asynchronisme.
         */
        sync_exchange(pr);

        /* Poster les Isend et Irecv initiaux pour les iterations suivantes */
        pack_and_send(pr);
        post_recvs(pr);
    }

    /* ---- Boucle principale ---- */
    /*
     * En mode asynchrone, la boucle est infinie (comme dans solver-api.c) :
     * seul le mecanisme de jeton (stop_flag) termine le calcul.
     * On ne peut pas borner par n_max iterations locales car sur reseau lent,
     * le jeton met plusieurs secondes par tour (32 hops × latence) et le
     * compteur local atteint n_max bien avant que TOK_MESS ne revienne a 0.
     *
     * En mode synchrone, on borne normalement par n_max.
     */
    for (iter = 0; pr->async_flag || iter < n_max; iter++) {

        if (pr->async_flag) {
            /*
             * Verifier si de nouveaux halos sont arrives.
             * On continue de recevoir meme en ST_SLEEP pour vider les messages
             * en vol et permettre a TOK_MESS de revenir a 0.
             */
            check_recvs(pr);
            check_sends(pr, 0 /* pas de force_wait */);
        } else {
            /* Mode synchrone : echanger les halos avant chaque iteration */
            sync_exchange(pr);
        }

        /* Calcul d'une iteration PageRank locale */
        {
            double t_c0 = MPI_Wtime();
            err_loc = pagerank_update(pr, r_new);
            memcpy(pr->r, r_new, pr->n_local * sizeof(double));
            pr_t_compute += MPI_Wtime() - t_c0;
        }

        if (pr->async_flag) {
            /*
             * Envoyer les halos mis a jour uniquement si le processus est actif.
             * En ST_SLEEP, on ne produit plus de nouveaux messages pour que
             * TOK_MESS puisse converger vers 0 (tous les messages en vol recus).
             */
            if (pr->state != ST_SLEEP)
                pack_and_send(pr);

            /*
             * Automate d'etat local (meme logique que solver-api.c) :
             *
             *   ST_WORK  : le processus travaille normalement.
             *   ST_REST  : convergence locale detectee ; on fait un dernier
             *              envoi et on attend que les voisins le sachent aussi.
             *   ST_SLEEP : le processus se declare "converge" dans le jeton.
             *              Si un nouveau message arrive qui le remet en question,
             *              il revient en ST_WORK.
             */
            /*
             * Convergence locale = valeurs locales stables ET halos stables.
             * Sans la condition sur halo_err, le processus s'endort avec des
             * halos geles et converge vers un point fixe local incorrect.
             */
            int loc_conv = (err_loc < pr->tol) && (pr->halo_err < pr->tol);
            pr->halo_err = 0.0;

            switch (pr->state) {
            case ST_WORK:
                if (loc_conv || pr->stopinfo[TOK_TURN] >= n_max || iter >= n_max)
                    pr->state = ST_REST;   /* rev2 : plafond d'iterations locales */
                break;
            case ST_REST:
                /* Attendre que l'envoi precedent soit parti, puis envoyer les valeurs
                 * COURANTES avant de dormir (corrige le 01/12/2026 : sans ce dernier envoi,
                 * sur un reseau lent, les voisins gardaient un halo perime, souvent
                 * le halo initial, et le calcul s'arretait sur un point fixe faux ;
                 * meme logique que asynchronousSend_norm dans solver-api.c) */
                check_sends(pr, 1 /* force_wait */);
                pack_and_send(pr);
                pr->state = ST_SLEEP;
                break;
            case ST_SLEEP:
                if (!loc_conv && pr->stopinfo[TOK_TURN] < n_max && iter < n_max)
                    pr->state = ST_WORK;
                break;
            default:
                assert(0);
            }

            /* Faire circuler le jeton et tester le signal d'arret */
            token_handle(pr, iter == 0, pr->state == ST_SLEEP);
            get_stop_flag(pr);
            if (pr->stop_flag) break;

        } else {
            /* Mode synchrone : reduction globale de l'erreur */
            MPI_Allreduce(&err_loc, &err_glob, 1, MPI_DOUBLE, MPI_MAX,
                          pr->comm);
            if (err_glob < pr->tol) break;
        }
    }

    /* ---- Nettoyage des requetes asynchrones ---- */
    async_finalize(pr);

    /* Residuel final (synchrone dans les deux modes) */
    MPI_Allreduce(&err_loc, &err_glob, 1, MPI_DOUBLE, MPI_MAX, pr->comm);
    pr->final_err = err_glob;
    pr->n_iter    = iter;

    int detached_sz;
    void *detached_buf;
    MPI_Buffer_detach(&detached_buf, &detached_sz);
    free(detached_buf);

    free(r_new);
    return iter;
}


/* rev2 : statistiques SZ / calcul reduites sur le rang 0 */
void pagerankStats(pagerankData_t *pr)
{
    double loc[5] = {pr_sz_bytes_raw, pr_sz_bytes_comp, pr_sz_t_comp, pr_sz_t_decomp, (double)pr_sz_nmsg};
    double sum[5], mx[3] = {pr_sz_t_comp + pr_sz_t_decomp, pr_t_compute, pr_sz_err_max}, mxr[3];
    MPI_Reduce(loc, sum, 5, MPI_DOUBLE, MPI_SUM, 0, pr->comm);
    MPI_Reduce(mx, mxr, 3, MPI_DOUBLE, MPI_MAX, 0, pr->comm);
    if (pr->rank == 0) {
        if (pr->sz && sum[4] > 0)
            printf("SZ : %ld messages, raw %.0f bytes, compressed %.0f bytes, ratio = %.2f, mean compressed message = %.0f bytes\n"
                   "SZ : total compress time = %.3f s, decompress time = %.3f s (max per rank compress+decompress = %.3f s)\n",
                   (long)sum[4], sum[0], sum[1], sum[0] / sum[1], sum[1] / sum[4], sum[2], sum[3], mxr[0]);
        printf("Local update (compute) time, max over ranks = %.3f s\n", mxr[1]);
        if (pr_sz_check) printf("SZ : max actual compression error over all messages = %.3e\n", mxr[2]);
    }
}

/* rev2 : rassemble le vecteur de rang complet sur le rang 0 et l'ecrit en binaire (N doubles) */
void pagerankDump(pagerankData_t *pr, const char *fname)
{
    int *cnt = NULL, *dsp = NULL;
    double *all = NULL;
    if (pr->rank == 0) {
        cnt = malloc(pr->ncpu * sizeof(int));
        dsp = malloc(pr->ncpu * sizeof(int));
        all = malloc((size_t)pr->n_global * sizeof(double));
    }
    MPI_Gather(&pr->n_local, 1, MPI_INT, cnt, 1, MPI_INT, 0, pr->comm);
    if (pr->rank == 0) {
        dsp[0] = 0;
        for (int p = 1; p < pr->ncpu; p++) dsp[p] = dsp[p-1] + cnt[p-1];
    }
    MPI_Gatherv(pr->r, pr->n_local, MPI_DOUBLE, all, cnt, dsp, MPI_DOUBLE, 0, pr->comm);
    if (pr->rank == 0) {
        FILE *f = fopen(fname, "wb");
        if (f) { fwrite(all, sizeof(double), pr->n_global, f); fclose(f); }
        free(cnt); free(dsp); free(all);
    }
}

/* rev2 : lecture d'un vecteur initial complet (N doubles) ; chaque rang prend sa tranche */
int pagerankLoad(pagerankData_t *pr, const char *fname)
{
    FILE *f = fopen(fname, "rb");
    if (f == NULL) return 1;
    fseek(f, (long)pr->node_start * sizeof(double), SEEK_SET);
    size_t nr = fread(pr->r, sizeof(double), pr->n_local, f);
    fclose(f);
    return nr == (size_t)pr->n_local ? 0 : 1;
}
