#ifndef PAGERANK_DATA_H
#define PAGERANK_DATA_H

#include <mpi.h>

/*
 * Indices des voisins (partition 1D : gauche / droite)
 */
enum { LEFT=0, RIGHT, N2 };

/*
 * Champs du jeton de convergence (meme logique que solver-api.c)
 */
enum { TOK_CONV=0, TOK_MESS, TOK_TURN, TOK_LEN };

/*
 * Tags MPI
 */
enum { TAG_VEC=0, TAG_TOK, TAG_STOP, N_TAGS };

/*
 * Etats de l'automate de convergence asynchrone
 */
enum { ST_SLEEP=0, ST_REST, ST_WORK };

/*
 * Structure principale du solveur PageRank distribue
 *
 * Partition 1D : processus p possede les noeuds
 *   [node_start, node_start + n_local)
 *
 * Communication de bord : on echange les halo_size noeuds les plus a gauche /
 * a droite de chaque processus avec ses voisins immediats.
 *
 * Compression SZ optionnelle sur les buffers de bord, en mode synchrone
 * comme en mode asynchrone.
 */
typedef struct {

    /* Graphe */
    int n_global;       /* nombre total de noeuds                          */
    int n_local;        /* noeuds locaux du processus courant               */
    int node_start;     /* indice global du premier noeud local             */
    int halo_size;      /* taille des halos echanges de chaque cote        */

    /*
     * Adjacence entrante en format CSR (vue locale)
     *   in_ptr[i]..in_ptr[i+1]-1  : plage des aretes entrantes du noeud i
     *   in_src[e]                 : noeud source global de l'arete e
     *   in_coeff[e]               : 1 / out_degree(in_src[e])
     */
    int    *in_ptr;
    int    *in_src;
    double *in_coeff;
    int     nnz;

    /* Vecteur de rang local */
    double *r;
    double  damping;    /* facteur d'attenuation (typiquement 0.85)        */
    double  tol;

    /* Buffers d'echange de bord */
    double *send_left;  /* halo_size noeuds les plus a gauche → vers LEFT  */
    double *send_right; /* halo_size noeuds les plus a droite → vers RIGHT */
    double *recv_left;  /* halo recu de LEFT  (leurs noeuds les + a droite)*/
    double *recv_right; /* halo recu de RIGHT (leurs noeuds les + a gauche)*/

    /*
     * Buffers SZ packes (taille fixe max = buf_size)
     *   sbuf[d] : buffer d'envoi compresse vers direction d
     *   rbuf[d] : buffer de reception compresse depuis direction d
     *   buf[d]  : buffer temporaire pour la decompression
     */
    int   buf_size;
    char *sbuf[N2];
    char *rbuf[N2];
    char *buf[N2];

    /* MPI */
    MPI_Comm comm;
    int rank, ncpu;
    int topo[N2];       /* rang MPI du voisin LEFT/RIGHT (MPI_PROC_NULL si bord) */
    int has[N2];        /* 1 si le voisin existe                                  */

    /* Mode asynchrone / compression */
    int async_flag;
    int sz;             /* 0 = sans SZ, 1 = avec SZ                              */

    /* Requetes MPI non-bloquantes */
    MPI_Request vecSend[N2];
    MPI_Request vecRecv[N2];

    /* Compteurs de messages pour le jeton */
    int nsend, nrecv;

    /* Jeton de convergence (anneau) */
    int token[TOK_LEN];
    int stopinfo[TOK_LEN];
    int tok_flag, stop_flag;
    char dummy;                 /* octet factice pour le message STOP          */
    MPI_Request tokRecv;
    MPI_Request stopRecv;
    int tsrc, tdst;             /* source/destination du jeton dans l'anneau   */

    /* Automate local */
    int state;
    double halo_err;        /* max |nouveau_halo - ancien_halo| depuis dernier reset */
    double *halo_old;       /* buffer temporaire pour calcul de halo_err             */

    /* Statistiques */
    int    n_iter;
    double final_err;

} pagerankData_t;

#endif /* PAGERANK_DATA_H */
