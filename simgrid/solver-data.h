#ifndef SOLVER_DATA_H
#define SOLVER_DATA_H

/*
 * Dependances
 */

#include<mpi.h>


/*
 * Constantes enumerees
 */


// type de test arret

enum {
  ARRET_STD=0,
  ARRET_JCM_ABSOLU,
  ARRET_JCM_RELATIF,
  ARRET_JCM_MIXTE
};


enum {
  JINF=0,
  JSUP,
  KINF,
  KSUP,
  N4 // nombre de voisin dans la decomposition (N4=4)
};


enum {
  MAT_BAS=0,
  MAT_ARR,
  MAT_GAU,
  MAT_CEN,
  MAT_DRO,
  MAT_AVN,
  MAT_HAU,
  N_MAT
};


enum {
  TOK_CONV=0,
  TOK_MESS,
  TOK_TURN,
  TOK_LEN
};


enum {
  TAG_VEC=0,
  TAG_TOK,
  TAG_STOP,
  N_TAGS
};


enum {
  ST_SLEEP=0,
  ST_REST,
  ST_WORK,
  N_STATE
};


/*
 * Structure de donnee
 */

typedef struct _solverData {
  /* tests arret JCM */
  int type_test;
  int slide;
  double tol_abs, tol_rel;
  double *weight;

  /* parametres utilisateur */
  MPI_Comm mpiCom;
  int nx_glob, ny_glob, nz_glob, nnn_glob;

  /* decomposition et parallelisation */
  int rank, ncpu;
  int k0, j0; // placement des blocs dans le vecteur
  int nx, ny, nz; // taille du pb local (un bloc)

  // repartition pour tous les processeurs des tailles de blocs
  int *nz_tab, *k0_tab, *ny_tab, *j0_tab;

  int nby, nbz; // nombre de blocs
  int iby, ibz; // indice de blocs
  int vflags[N4], topo[N4]; // flag de voisinage et topologie 
  int nnn_par; // taille du vecteur local (nb d'element d'un bloc)

  /* messages */
  double *RBUFYSUP, *RBUFYINF;
  double *RBUFZSUP, *RBUFZINF;
  double *SBUFYSUP, *SBUFYINF;
  double *SBUFZSUP, *SBUFZINF;

  char **buf;
  char **sbuf;
  char **rbuf;


  /* asynchronisme */
  int sz;
  int async_flag;
  int token[TOK_LEN], stopinfo[TOK_LEN];
  int nsend, nrecv;
  int initbuf, tok_flag, stop_flag;
  char dummy;
  MPI_Request tokRecv, stopRecv;
  MPI_Request vecSend[N4], vecRecv[N4];
  double *recvBuf[N4], *sendBuf[N4];
  int nmess[N4];
  int state;
  int tdst, tsrc;
  int pack_i[N4][5];

  /* iterations externes */
  int n_ext;
  /* changement de variable */
  int chvar;

  /* instrumentation */
  int *relax_tab, total_relax;
  int nturn, nturn_max;
  double final_residual;
  long nb_data_sent;
  int nb_sent;
} solverData_t;

#endif
