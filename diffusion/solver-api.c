#include "common.h"

#include <mpi.h>

#include <float.h>

#include "solver-data.h"
#include "solver-api.h"
#include "sz.h"
#include "math.h"

/*
 * Initialisation
 */

static int splitPeers(int ncpu, int *nbz, int *nby)
{
  int iz, iy, *trials, i, i_start;

  trials = calloc(ncpu, sizeof(int));
  for (iz = 1; iz <= ncpu; iz++)
  {
    iy = ncpu / iz;
    if (iy * iz != ncpu)
      trials[iz - 1] = 0;
    else
      trials[iz - 1] = iy;
  }
  i_start = floor(sqrt(ncpu));
  for (i = i_start; i >= 0; i--)
  {
    if (trials[i] != 0)
      break;
  }
  assert((i + 1) * trials[i] == ncpu);
  *nbz = i + 1;
  *nby = trials[i];

  free(trials);
  return (0);
}

static int allocTables(solverData_t *alldat)
{
  alldat->ny_tab = calloc(alldat->nby, sizeof(int));
  alldat->nz_tab = calloc(alldat->nbz, sizeof(int));

  alldat->j0_tab = calloc(alldat->nby, sizeof(int));
  alldat->k0_tab = calloc(alldat->nbz, sizeof(int));

  return (alldat->ny_tab == NULL ||
          alldat->nz_tab == NULL ||
          alldat->j0_tab == NULL ||
          alldat->k0_tab == NULL);
}

#define MIN_N 4
static int splitDomain(int n, int *n_tab, int *k_tab, int nb)
{
  int n_loc, ierr, i, n_rem, j, chk;

  ierr = 0;
  if (n < MIN_N)
  {
    ierr = 1;
    goto splitDomain_end0;
  }

  n_loc = n / nb;
  if (n_loc < 1)
  {
    ierr = 1;
    goto splitDomain_end0;
  }

  if (nb == 1)
  {
    n_tab[0] = n;
    k_tab[0] = 0;
    goto splitDomain_end0;
  }

  n_rem = n - nb * n_loc;
  assert(n_rem < nb);
  assert(n_rem >= 0);
  assert(n == n_rem + nb * n_loc);

  for (i = 0; i < nb; i++)
  {
    n_tab[i] = n_loc;
  }
  for (i = 0, j = nb - 1; i < n_rem; i++, j--)
  {
    assert(j >= 0);
    n_tab[j]++;
  }
  for (i = 0, chk = 0; i < nb; i++)
  {
    chk += n_tab[i];
  }
  assert(chk == n);

  k_tab[0] = 0;
  for (i = 1; i < nb; i++)
  {
    k_tab[i] = k_tab[i - 1] + n_tab[i - 1];
  }
  assert(k_tab[nb - 1] < n);

splitDomain_end0:
  return (ierr);
}

static void setSubvector(solverData_t *alldat)
{
  alldat->iby = alldat->rank % alldat->nby;
  alldat->ibz = alldat->rank / alldat->nby;
  assert(alldat->iby >= 0);
  assert(alldat->ibz >= 0);
  assert(alldat->iby < alldat->nby);
  assert(alldat->ibz < alldat->nbz);

  alldat->nx = alldat->nx_glob;
  alldat->nz = alldat->nz_tab[alldat->ibz];
  alldat->ny = alldat->ny_tab[alldat->iby];
  alldat->k0 = alldat->k0_tab[alldat->ibz];
  alldat->j0 = alldat->j0_tab[alldat->iby];
}

static void setNeighbours(solverData_t *alldat)
{
  alldat->vflags[JINF] = (alldat->iby == 0 ? 0 : 1);
  alldat->vflags[JSUP] = (alldat->iby == alldat->nby - 1 ? 0 : 1);
  alldat->vflags[KINF] = (alldat->ibz == 0 ? 0 : 1);
  alldat->vflags[KSUP] = (alldat->ibz == alldat->nbz - 1 ? 0 : 1);
}

static void setTopology(solverData_t *alldat)
{
  if (alldat->vflags[KINF] == 1)
  {
    alldat->topo[KINF] = alldat->rank - alldat->nby;
  }
  else
    alldat->topo[KINF] = MPI_PROC_NULL;
  if (alldat->vflags[KSUP] == 1)
  {
    alldat->topo[KSUP] = alldat->rank + alldat->nby;
  }
  else
    alldat->topo[KSUP] = MPI_PROC_NULL;
  if (alldat->vflags[JINF] == 1)
  {
    alldat->topo[JINF] = alldat->rank - 1;
  }
  else
    alldat->topo[JINF] = MPI_PROC_NULL;
  if (alldat->vflags[JSUP] == 1)
  {
    alldat->topo[JSUP] = alldat->rank + 1;
  }
  else
    alldat->topo[JSUP] = MPI_PROC_NULL;
}

static int allocBuffers(solverData_t *alldat)
{
  alldat->SBUFYSUP = calloc(alldat->nx * alldat->nz, sizeof(double));
  alldat->SBUFYINF = calloc(alldat->nx * alldat->nz, sizeof(double));
  alldat->RBUFYSUP = calloc(alldat->nx * alldat->nz, sizeof(double));
  alldat->RBUFYINF = calloc(alldat->nx * alldat->nz, sizeof(double));

  alldat->SBUFZSUP = calloc(alldat->nx * alldat->ny, sizeof(double));
  alldat->SBUFZINF = calloc(alldat->nx * alldat->ny, sizeof(double));
  alldat->RBUFZSUP = calloc(alldat->nx * alldat->ny, sizeof(double));
  alldat->RBUFZINF = calloc(alldat->nx * alldat->ny, sizeof(double));

  int size = 18 * (alldat->nx * alldat->ny) + 100;

  alldat->buf = (char **)malloc(4 * sizeof(char *));
  alldat->sbuf = (char **)malloc(4 * sizeof(char *));
  alldat->rbuf = (char **)malloc(4 * sizeof(char *));

  for (int i = 0; i < 4; i++)
  {
    alldat->buf[i] = (char *)malloc(size);
    alldat->rbuf[i] = (char *)malloc(size);
    alldat->sbuf[i] = (char *)malloc(size);
  }

  return (alldat->SBUFYINF == NULL ||
          alldat->SBUFYSUP == NULL ||
          alldat->SBUFZINF == NULL ||
          alldat->SBUFZSUP == NULL ||
          alldat->RBUFYINF == NULL ||
          alldat->RBUFYSUP == NULL ||
          alldat->RBUFZINF == NULL ||
          alldat->RBUFZSUP == NULL);
}

int solverInit(solverData_t *alldat, MPI_Comm mpiEnv,
               int nx, int ny, int nz, int async, int sz, char *msg)
{
  int ierr, i;
  char hello[4096], buff[256];

  alldat->mpiCom = mpiEnv;
  alldat->nx_glob = nx;
  alldat->ny_glob = ny;
  alldat->nz_glob = nz;
  alldat->sz = sz;

  ierr = MPI_Comm_size(alldat->mpiCom, &alldat->ncpu);
  ierr = MPI_Comm_rank(alldat->mpiCom, &alldat->rank);

  strcpy(hello, "");
  sprintf(buff,
          "*** %s on rank %i with %i cpu\n", msg, alldat->rank, alldat->ncpu);
  strcat(hello, buff);

  splitPeers(alldat->ncpu, &alldat->nbz, &alldat->nby);
  sprintf(buff, "*** domain decomposition : %i x %i = %i\n",
          alldat->nby, alldat->nbz, alldat->ncpu);
  strcat(hello, buff);

  ierr += allocTables(alldat);
  assert(ierr == 0);

  splitDomain(alldat->ny_glob, alldat->ny_tab, alldat->j0_tab, alldat->nby);
  splitDomain(alldat->nz_glob, alldat->nz_tab, alldat->k0_tab, alldat->nbz);

  setSubvector(alldat);
  sprintf(buff, "*** subvector : start = (%i,%i) size = (%i,%i)\n",
          alldat->j0, alldat->k0, alldat->ny, alldat->nz);
  strcat(hello, buff);

  setNeighbours(alldat);
  sprintf(buff, "*** voisinage :\n");
  strcat(hello, buff);
  for (i = JINF; i < N4; i++)
  {
    sprintf(buff, "%i ", alldat->vflags[i]);
    strcat(hello, buff);
  }
  sprintf(buff, "\n");
  strcat(hello, buff);

  setTopology(alldat);
  sprintf(buff, "*** topologie :\n");
  strcat(hello, buff);
  for (i = JINF; i < N4; i++)
  {
    sprintf(buff, "%i ", alldat->topo[i]);
    strcat(hello, buff);
  }
  sprintf(buff, "\n");
  strcat(hello, buff);

  if (async && alldat->ncpu > 1)
  {
    alldat->async_flag = 1;
    sprintf(buff, "*** Asynchonous algorithms ***\n");
    strcat(hello, buff);
  }
  else
  {
    alldat->async_flag = 0;
    sprintf(buff, "*** Synchonous or Sequential algorithms ***\n");
    strcat(hello, buff);
  }

  // valeur par defaut figee
  alldat->n_ext = 1;

  ierr = allocBuffers(alldat);
  assert(ierr == 0);

  alldat->nnn_par = alldat->nx * alldat->ny * alldat->nz;
  alldat->nnn_glob = alldat->nx_glob * alldat->ny_glob * alldat->nz_glob;

  alldat->relax_tab = calloc(alldat->ncpu, sizeof(int));

  /*
  printf("%s\n",hello);
  */
  return (0);
}

/*
 * Nettoyage
 */

int solverReset(solverData_t *alldat)
{
  int ierr;

  ierr = MPI_Barrier(alldat->mpiCom);

  free(alldat->weight);

  free(alldat->ny_tab);
  free(alldat->j0_tab);
  free(alldat->nz_tab);
  free(alldat->k0_tab);

  free(alldat->SBUFYSUP);
  free(alldat->SBUFYINF);
  free(alldat->RBUFYSUP);
  free(alldat->RBUFYINF);

  free(alldat->SBUFZSUP);
  free(alldat->SBUFZINF);
  free(alldat->RBUFZSUP);
  free(alldat->RBUFZINF);

  free(alldat->relax_tab);

  for (int i = 0; i < 4; i++)
  {
    free(alldat->buf[i]);
    free(alldat->rbuf[i]);
    free(alldat->sbuf[i]);
  }

  free(alldat->buf);
  free(alldat->sbuf);
  free(alldat->rbuf);

  return (0);
}

/*
 * Sous ensemble de BLAS
 */

void my_dinit(int n, double val, double *tab, int stride)
{
  int i, is;

  switch (stride)
  {
  case (1):
    for (i = 0; i < n; i++)
    {
      tab[i] = val;
    }
    break;
  default:
    for (i = 0, is = 0; i < n; i++, is += stride)
    {
      tab[is] = val;
    }
    break;
  }
}

void my_daxpy(int n, double a, double *x, int sx, double *y, int sy)
{
  int i, isx, isy;

  for (i = 0, isx = 0, isy = 0; i < n; i++, isx += sx, isy += sy)
  {
    y[isy] += a * x[isx];
  }
}

void my_dscal(int n, double a, double *x, int sx)
{
  int i, isx;

  for (i = 0, isx = 0; i < n; i++, isx += sx)
  {
    x[isx] = a * x[isx];
  }
}

void my_dcpy(int n, double *x, double *y)
{
  int i;

  for (i = 0; i < n; i++)
    y[i] = x[i];
}

double my_dnrm2(int n, double *X, int incr)
{
  int i, is;
  double accu;

  accu = 0.;
  for (i = 0, is = 0; i < n; i++, is += incr)
  {
    accu += (X[is] * X[is]);
  }

  return (sqrt(accu));
}

double my_dnrminf(int n, double *X, int incr)
{
  int i, is;
  double accu, abs;

  accu = 0.;
  for (i = 0, is = 0; i < n; i++, is += incr)
  {
    abs = (X[is] >= 0. ? X[is] : -X[is]);
    if (abs > accu)
      accu = abs;
  }

  return (accu);
}

double my_dnrminf_w(int n, double *X, int incr, double *weight)
{
  int i, is;
  double accu, abs;

  accu = 0.;
  for (i = 0, is = 0; i < n; i++, is += incr)
  {
    double w = DBL_EPSILON + (weight[is] >= 0 ? weight[is] : -weight[is]);
    abs = (X[is] >= 0. ? X[is] / w : -X[is] / w);
    if (abs > accu)
      accu = abs;
  }

  return (accu);
}

/*
 * Asynchrone
 */

static char *bsend_buf_rev2 = NULL;   /* rev2 : tampon MPI_Bsend pour le jeton et le signal STOP */

int asyncInit(solverData_t *alldat)
{
  if (bsend_buf_rev2 == NULL)
  {
    int bsz = (TOK_LEN * sizeof(int) + MPI_BSEND_OVERHEAD) * 64 + (1 + MPI_BSEND_OVERHEAD) * (alldat->ncpu + 8) + 65536;
    bsend_buf_rev2 = malloc(bsz);
    MPI_Buffer_attach(bsend_buf_rev2, bsz);
  }
  int ierr;

  if (!alldat->async_flag)
    return (1);

  ierr = 0;

  alldat->state = ST_WORK;
  alldat->initbuf = 1;
  alldat->nsend = alldat->nrecv = 0;
  alldat->token[TOK_CONV] = alldat->stopinfo[TOK_CONV] = 0;
  alldat->token[TOK_MESS] = alldat->stopinfo[TOK_MESS] = 0;
  alldat->token[TOK_TURN] = alldat->stopinfo[TOK_TURN] = 0;
  alldat->tok_flag = alldat->stop_flag = 0;

  alldat->tsrc = (alldat->rank == 0 ? alldat->ncpu - 1 : alldat->rank - 1);
  alldat->tdst = (alldat->rank == alldat->ncpu - 1 ? 0 : alldat->rank + 1);

  ierr += MPI_Irecv(&alldat->dummy, 1, MPI_CHAR, 0, TAG_STOP,
                    alldat->mpiCom, &alldat->stopRecv);

  alldat->nmess[JINF] = alldat->nmess[JSUP] = alldat->nx * alldat->nz;
  alldat->nmess[KINF] = alldat->nmess[KSUP] = alldat->nx * alldat->ny;

  alldat->recvBuf[JINF] = alldat->RBUFYINF;
  alldat->recvBuf[JSUP] = alldat->RBUFYSUP;
  alldat->recvBuf[KINF] = alldat->RBUFZINF;
  alldat->recvBuf[KSUP] = alldat->RBUFZSUP;

  alldat->sendBuf[JINF] = alldat->SBUFYINF;
  alldat->sendBuf[JSUP] = alldat->SBUFYSUP;
  alldat->sendBuf[KINF] = alldat->SBUFZINF;
  alldat->sendBuf[KSUP] = alldat->SBUFZSUP;

  alldat->pack_i[JINF][0] = alldat->nx;
  alldat->pack_i[JINF][1] = alldat->nz;
  alldat->pack_i[JINF][2] = 0;
  alldat->pack_i[JINF][3] = 1;
  alldat->pack_i[JINF][4] = alldat->nx * alldat->ny;

  alldat->pack_i[JSUP][0] = alldat->nx;
  alldat->pack_i[JSUP][1] = alldat->nz;
  alldat->pack_i[JSUP][2] = alldat->nx * (alldat->ny - 1);
  alldat->pack_i[JSUP][3] = 1;
  alldat->pack_i[JSUP][4] = alldat->nx * alldat->ny;

  alldat->pack_i[KINF][0] = alldat->nx;
  alldat->pack_i[KINF][1] = alldat->ny;
  alldat->pack_i[KINF][2] = 0;
  alldat->pack_i[KINF][3] = 1;
  alldat->pack_i[KINF][4] = alldat->nx;

  alldat->pack_i[KSUP][0] = alldat->nx;
  alldat->pack_i[KSUP][1] = alldat->ny;
  alldat->pack_i[KSUP][2] = alldat->nx * alldat->ny * (alldat->nz - 1);
  alldat->pack_i[KSUP][3] = 1;
  alldat->pack_i[KSUP][4] = alldat->nx;

  assert(ierr == 0);
  return (ierr);
}

int getStopFlag(solverData_t *alldat)
{
  int crit, ip, ierr;
  MPI_Status st;

  if (!alldat->async_flag)
    return (1);

  ierr = 0;

  if (alldat->rank == 0)
  {
    crit = (alldat->stopinfo[TOK_MESS] == 0 &&
            alldat->stopinfo[TOK_CONV]);

    if (crit)
    {
      for (ip = 0; ip < alldat->ncpu; ip++)
      {
        ierr += MPI_Bsend(&alldat->dummy, 1, MPI_CHAR, ip, TAG_STOP,
                          alldat->mpiCom);
      }
    }
  }

  ierr += MPI_Test(&alldat->stopRecv, &alldat->stop_flag, &st);

  assert(ierr == 0);
  return (ierr);
}

int tokenHandle(solverData_t *alldat, int start, int loc_conv)
{
  int ierr, i;
  MPI_Status st;

  if (!alldat->async_flag)
    return (1);

  ierr = 0;

  if (start)
  {
    /*
     * First time
     */
    if (alldat->rank == 0)
    {
      /*
       * Master
       */
      alldat->token[TOK_CONV] = loc_conv;
      alldat->token[TOK_MESS] = alldat->nsend - alldat->nrecv;
      alldat->nsend = alldat->nrecv = 0;
      for (i = 0; i < TOK_LEN; i++)
        alldat->stopinfo[i] = alldat->token[i];

      ierr += MPI_Bsend(alldat->token, TOK_LEN, MPI_INT, alldat->tdst, TAG_TOK,
                        alldat->mpiCom);
      ierr += MPI_Irecv(alldat->token, TOK_LEN, MPI_INT, alldat->tsrc, TAG_TOK,
                        alldat->mpiCom, &alldat->tokRecv);
    }
    else
    {
      /*
       * Slave
       */
      ierr += MPI_Irecv(alldat->token, TOK_LEN, MPI_INT, alldat->tsrc, TAG_TOK,
                        alldat->mpiCom, &alldat->tokRecv);
    }
  }
  else
  {
    /*
     * Routine
     */
    ierr += MPI_Test(&alldat->tokRecv, &alldat->tok_flag, &st);

    if (alldat->tok_flag)
    {
      /*
       * Save token
       */
      for (i = 0; i < TOK_LEN; i++)
        alldat->stopinfo[i] = alldat->token[i];

      if (alldat->rank == 0)
      {
        /*
         * Master
         */
        alldat->token[TOK_CONV] = loc_conv;
        alldat->token[TOK_TURN]++;
      }
      else
      {
        /*
         * Slave
         */
        alldat->token[TOK_CONV] = alldat->token[TOK_CONV] && loc_conv;
      }
      /*
       * Both
       */
      alldat->token[TOK_MESS] += (alldat->nsend - alldat->nrecv);
      alldat->nsend = alldat->nrecv = 0;
      ierr += MPI_Bsend(alldat->token, TOK_LEN, MPI_INT, alldat->tdst, TAG_TOK,
                        alldat->mpiCom);
      ierr += MPI_Irecv(alldat->token, TOK_LEN, MPI_INT, alldat->tsrc, TAG_TOK,
                        alldat->mpiCom, &alldat->tokRecv);
    }
  }

  assert(ierr == 0);
  return (ierr);
}

void all_pack(int n1, int n2, double *Vec, int incr1, int incr2,
              double *buf)
{
  int p, nbuf, i1, i2, ofs, i1s;

  nbuf = n1 * n2;
  i1 = i2 = 0;
  ofs = 0;
  i1s = 0;
  for (p = 0; p < nbuf; p++)
  {
    buf[p] = Vec[i1s + ofs];

    if (++i1 < n1)
    {
      i1s += incr1;
    }
    else
    {
      if (++i2 < n2)
      {
        ofs += incr2;
      }
      else
      {
        i2 = 0;
        ofs = 0;
        assert(p == nbuf - 1);
      }
      i1 = 0;
      i1s = 0;
    }
  }
}

/* rev2 : instrumentation SZ et temps de calcul (sommes locales, reduites dans makeReport) */
double sz_t_comp = 0.0, sz_t_decomp = 0.0, sz_bytes_raw = 0.0, sz_bytes_comp = 0.0, t_compute = 0.0;
long sz_nmsg = 0;
int sz_check = 0;             /* rev2 : si 1, mesure l'erreur reelle de compression de chaque message */
int sync_nb = 0;              /* rev2 (01/12) : echanges synchrones non bloquants sans compression */
int sz_ssend = 1;             /* rev2 : envois asynchrones compresses en mode synchrone (MPI_Issend) : au plus un message en vol par voisin */
static int mympi_use_ssend = 0;
double sz_err_max = 0.0;

void MyMPI_Isend(void *buf, int count, MPI_Datatype datatype, int dest, int tag,
                 MPI_Comm comm, MPI_Request *req, char *buf2, int size)
{

  if (dest >= 0)
  {
    size_t l1sz;              /* rev2 : SZ_compress attend un size_t* (etait un int*) */
    int l1;
    size_t r5 = 0;
    size_t r4 = 0;
    size_t r3 = 0;
    size_t r2 = 0;
    size_t r1 = 0;

    int pos = 0;
    double t0 = MPI_Wtime();

    // printf("count %d  size %d\n",count,size);

    // for(int i=0;i<count;i++)
    //   printf("%f ",((double*)buf)[i]);
    // printf("\n");

    // printf("%d %d %d %d %d %d\n",data->neighbor[XINF],data->neighbor[XSUP],data->neighbor[YINF],data->neighbor[YSUP],data->neighbor[ZINF],data->neighbor[ZSUP]);
    unsigned char *res = SZ_compress(SZ_DOUBLE, buf, &l1sz, r5, r4, r3, r2, count);
    l1 = (int)l1sz;
    sz_t_comp += MPI_Wtime() - t0;
    if (sz_check)
    {
      double *chk = SZ_decompress(SZ_DOUBLE, res, l1sz, r5, r4, r3, r2, (size_t)count);
      for (int i = 0; i < count; i++)
      {
        double d = fabs(chk[i] - ((double *)buf)[i]);
        if (d > sz_err_max) sz_err_max = d;
      }
      free(chk);
    }
    sz_bytes_raw += (double)count * sizeof(double);
    sz_bytes_comp += (double)l1;
    sz_nmsg++;

    MPI_Pack(&l1, 1, MPI_INT, buf2, size, &pos, comm);
    MPI_Pack(res, l1, MPI_CHAR, buf2, size, &pos, comm);
    //printf("send l1 %d pos %d  size %d  \n",l1,pos,size);

    if (mympi_use_ssend)
      MPI_Issend(buf2, pos, MPI_PACKED, dest, tag, comm, req);
    else
      MPI_Isend(buf2, pos, MPI_PACKED, dest, tag, comm, req);
    
    

    // double *mybuf = SZ_decompress(SZ_DOUBLE, res, l1, r5, r4, r3, r2, count);

    // double max_diff=0;

    
    //   for(int i=0;i<10;i++)
    //     printf("%e %e --- ",((double*)buf)[i],mybuf[i]);

    // for(int i=0;i<count;i++) {
    //   double aa=fabs(((double*)buf)[i]-mybuf[i]);
    //   if(max_diff<aa)
    //     max_diff=aa;
    // }
    // if(max_diff>0) printf("max %e\n",max_diff);
    
    
    
    free(res);
  }
}

// void MyMPI_Recv(void **buf, int count, MPI_Datatype datatype, int source, int tag,
//               MPI_Comm comm, char *rbuf,char *buf2,int size) {

// 	if(source>=0) {
// 		int l1;
// 		size_t r5 = 0;
// 		size_t r4 = 0;
// 		size_t r3 = 0;
// 		size_t r2 = 0;
// 		size_t r1 = count;

// 		MPI_Status sta;
// 		//printf("%d %d %d %d %d %d\n",data->neighbor[XINF],data->neighbor[XSUP],data->neighbor[YINF],data->neighbor[YSUP],data->neighbor[ZINF],data->neighbor[ZSUP]);

// 		int pos=0;

// 		MPI_Recv(buf2, size, MPI_PACKED, source, tag, comm, &sta);
// 		MPI_Unpack(buf2,size,&pos,&l1,1,MPI_INT,comm);
// 		MPI_Unpack(buf2,size,&pos,rbuf,l1,MPI_CHAR,comm);
// 		//printf("recv l1 %d rbuf %x pos %d\n",l1, rbuf,pos);

// 		*buf=SZ_decompress(SZ_DOUBLE, rbuf, l1, r5, r4, r3, r2, r1);

// 		// for(int i=0;i<count;i++)
// 		// 	printf("%f ",((double*)buf)[i]);

// 	}
// }

void MyMPI_Irecv(int count, MPI_Datatype datatype, int source, int tag,
                 MPI_Comm comm, MPI_Request *req, char *buf2, int size)
{

  if (source >= 0)
  {
    int l1;
    size_t r5 = 0;
    size_t r4 = 0;
    size_t r3 = 0;
    size_t r2 = 0;
    size_t r1 = count;

    MPI_Status sta;
    // printf("%d %d %d %d %d %d\n",data->neighbor[XINF],data->neighbor[XSUP],data->neighbor[YINF],data->neighbor[YSUP],data->neighbor[ZINF],data->neighbor[ZSUP]);

    int pos = 0;

    MPI_Irecv(buf2, size, MPI_PACKED, source, tag, comm, req);
  }
}

void MyMPI_Decompress(double *buf, int count, MPI_Datatype datatype, int source, int tag,
                      MPI_Comm comm, MPI_Request *req, char *rbuf, char *buf2, int size)
{

  if (source >= 0)
  {
    int l1;
    size_t r5 = 0;
    size_t r4 = 0;
    size_t r3 = 0;
    size_t r2 = 0;
    size_t r1 = count;

    MPI_Status sta;
    // printf("%d %d %d %d %d %d\n",data->neighbor[XINF],data->neighbor[XSUP],data->neighbor[YINF],data->neighbor[YSUP],data->neighbor[ZINF],data->neighbor[ZSUP]);

    int pos = 0;

    MPI_Unpack(buf2, size, &pos, &l1, 1, MPI_INT, comm);
    MPI_Unpack(buf2, size, &pos, rbuf, l1, MPI_CHAR, comm);
    // printf("recv l1 %d rbuf %x pos %d\n",l1, rbuf,pos);

    double t0 = MPI_Wtime();
    double *mybuf = SZ_decompress(SZ_DOUBLE, rbuf, l1, r5, r4, r3, r2, r1);
    memcpy(buf, mybuf, sizeof(double) * count);
    free(mybuf);
    sz_t_decomp += MPI_Wtime() - t0;
  }
}

static int synchronous_norm(solverData_t *alldat, double *Vec)
{
  int ierr, nmess_y, nmess_z, ofs_z, ofs_y;
  MPI_Status st;

  nmess_y = alldat->nx * alldat->nz;
  nmess_z = alldat->nx * alldat->ny;
  ofs_z = nmess_z * (alldat->nz - 1);
  ofs_y = alldat->nx * (alldat->ny - 1);

  ierr = 0;

  /* rev2 (01/12) : option syncnb1 = memes echanges non bloquants simultanes que synchronous_sz,
     sans compression, pour comparer a schema de communication identique */
  if (sync_nb) {
    MPI_Request rq[8];
    all_pack(alldat->nx, alldat->nz, Vec, 1, alldat->nx * alldat->ny, alldat->SBUFYINF);
    all_pack(alldat->nx, alldat->nz, Vec + ofs_y, 1, alldat->nx * alldat->ny, alldat->SBUFYSUP);
    all_pack(alldat->nx, alldat->ny, Vec, 1, alldat->nx, alldat->SBUFZINF);
    all_pack(alldat->nx, alldat->ny, Vec + ofs_z, 1, alldat->nx, alldat->SBUFZSUP);
    ierr += MPI_Isend(alldat->SBUFYINF, nmess_y, MPI_DOUBLE, alldat->topo[JINF], TAG_VEC, alldat->mpiCom, &rq[0]);
    ierr += MPI_Isend(alldat->SBUFYSUP, nmess_y, MPI_DOUBLE, alldat->topo[JSUP], TAG_VEC, alldat->mpiCom, &rq[1]);
    ierr += MPI_Isend(alldat->SBUFZINF, nmess_z, MPI_DOUBLE, alldat->topo[KINF], TAG_VEC, alldat->mpiCom, &rq[2]);
    ierr += MPI_Isend(alldat->SBUFZSUP, nmess_z, MPI_DOUBLE, alldat->topo[KSUP], TAG_VEC, alldat->mpiCom, &rq[3]);
    ierr += MPI_Irecv(alldat->RBUFYSUP, nmess_y, MPI_DOUBLE, alldat->topo[JSUP], TAG_VEC, alldat->mpiCom, &rq[4]);
    ierr += MPI_Irecv(alldat->RBUFYINF, nmess_y, MPI_DOUBLE, alldat->topo[JINF], TAG_VEC, alldat->mpiCom, &rq[5]);
    ierr += MPI_Irecv(alldat->RBUFZSUP, nmess_z, MPI_DOUBLE, alldat->topo[KSUP], TAG_VEC, alldat->mpiCom, &rq[6]);
    ierr += MPI_Irecv(alldat->RBUFZINF, nmess_z, MPI_DOUBLE, alldat->topo[KINF], TAG_VEC, alldat->mpiCom, &rq[7]);
    ierr += MPI_Waitall(8, rq, MPI_STATUSES_IGNORE);
    assert(ierr == 0);
    return (ierr);
  }

  all_pack(alldat->nx, alldat->nz, Vec, 1, alldat->nx * alldat->ny,
           alldat->SBUFYINF);
  ierr += MPI_Sendrecv(
      alldat->SBUFYINF, nmess_y, MPI_DOUBLE, alldat->topo[JINF], TAG_VEC,
      alldat->RBUFYSUP, nmess_y, MPI_DOUBLE, alldat->topo[JSUP], TAG_VEC,
      alldat->mpiCom, &st);

  all_pack(alldat->nx, alldat->nz, Vec + ofs_y, 1, alldat->nx * alldat->ny,
           alldat->SBUFYSUP);
  ierr += MPI_Sendrecv(
      alldat->SBUFYSUP, nmess_y, MPI_DOUBLE, alldat->topo[JSUP], TAG_VEC,
      alldat->RBUFYINF, nmess_y, MPI_DOUBLE, alldat->topo[JINF], TAG_VEC,
      alldat->mpiCom, &st);

  all_pack(alldat->nx, alldat->ny, Vec, 1, alldat->nx,
           alldat->SBUFZINF);
  ierr += MPI_Sendrecv(
      alldat->SBUFZINF, nmess_z, MPI_DOUBLE, alldat->topo[KINF], TAG_VEC,
      alldat->RBUFZSUP, nmess_z, MPI_DOUBLE, alldat->topo[KSUP], TAG_VEC,
      alldat->mpiCom, &st);

  all_pack(alldat->nx, alldat->ny, Vec + ofs_z, 1, alldat->nx,
           alldat->SBUFZSUP);
  ierr += MPI_Sendrecv(
      alldat->SBUFZSUP, nmess_z, MPI_DOUBLE, alldat->topo[KSUP], TAG_VEC,
      alldat->RBUFZINF, nmess_z, MPI_DOUBLE, alldat->topo[KINF], TAG_VEC,
      alldat->mpiCom, &st);

  assert(ierr == 0);
  return (ierr);
}

static int synchronous_sz(solverData_t *alldat, double *Vec)
{
  int ierr, nmess_y, nmess_z, ofs_z, ofs_y;
  MPI_Status st;

  nmess_y = alldat->nx * alldat->nz;
  nmess_z = alldat->nx * alldat->ny;
  ofs_z = nmess_z * (alldat->nz - 1);
  ofs_y = alldat->nx * (alldat->ny - 1);

  // printf("nx %d ny %d\n",alldat->nx , alldat->ny);
  ierr = 0;
  int size = 18* (alldat->nx * alldat->ny) + 100;
  // printf("size %d\n",size);

  MPI_Request req[8];
  MPI_Status sta;

  for (int i = 0; i < 8; i++)
    req[i] = 0;

  all_pack(alldat->nx, alldat->nz, Vec, 1, alldat->nx * alldat->ny,
           alldat->SBUFYINF);

  all_pack(alldat->nx, alldat->nz, Vec + ofs_y, 1, alldat->nx * alldat->ny,
           alldat->SBUFYSUP);

  all_pack(alldat->nx, alldat->ny, Vec, 1, alldat->nx,
           alldat->SBUFZINF);

  all_pack(alldat->nx, alldat->ny, Vec + ofs_z, 1, alldat->nx,
           alldat->SBUFZSUP);

  // ierr += MPI_Sendrecv(
  //     alldat->SBUFYINF,nmess_y,MPI_DOUBLE,alldat->topo[JINF],TAG_VEC,
  //     alldat->RBUFYSUP,nmess_y,MPI_DOUBLE,alldat->topo[JSUP],TAG_VEC,
  //     alldat->mpiCom,& st);

  // ierr += MPI_Sendrecv(
  //     alldat->SBUFYSUP,nmess_y,MPI_DOUBLE,alldat->topo[JSUP],TAG_VEC,
  //     alldat->RBUFYINF,nmess_y,MPI_DOUBLE,alldat->topo[JINF],TAG_VEC,
  //     alldat->mpiCom,& st);

  // ierr += MPI_Sendrecv(
  //     alldat->SBUFZINF,nmess_z,MPI_DOUBLE,alldat->topo[KINF],TAG_VEC,
  //     alldat->RBUFZSUP,nmess_z,MPI_DOUBLE,alldat->topo[KSUP],TAG_VEC,
  //     alldat->mpiCom,& st);

  // ierr += MPI_Sendrecv(
  //     alldat->SBUFZSUP,nmess_z,MPI_DOUBLE,alldat->topo[KSUP],TAG_VEC,
  //     alldat->RBUFZINF,nmess_z,MPI_DOUBLE,alldat->topo[KINF],TAG_VEC,
  //     alldat->mpiCom,& st);

  MyMPI_Isend(alldat->SBUFYINF, nmess_y, MPI_DOUBLE, alldat->topo[JINF], TAG_VEC, alldat->mpiCom, &req[0], alldat->sbuf[0], size);
  MyMPI_Isend(alldat->SBUFYSUP, nmess_y, MPI_DOUBLE, alldat->topo[JSUP], TAG_VEC, alldat->mpiCom, &req[1], alldat->sbuf[1], size);
  MyMPI_Isend(alldat->SBUFZINF, nmess_z, MPI_DOUBLE, alldat->topo[KINF], TAG_VEC, alldat->mpiCom, &req[2], alldat->sbuf[2], size);
  MyMPI_Isend(alldat->SBUFZSUP, nmess_z, MPI_DOUBLE, alldat->topo[KSUP], TAG_VEC, alldat->mpiCom, &req[3], alldat->sbuf[3], size);

  MyMPI_Irecv(nmess_y, MPI_DOUBLE, alldat->topo[JSUP], TAG_VEC, alldat->mpiCom, &req[4], alldat->rbuf[0], size);
  MyMPI_Irecv(nmess_y, MPI_DOUBLE, alldat->topo[JINF], TAG_VEC, alldat->mpiCom, &req[5], alldat->rbuf[1], size);
  MyMPI_Irecv(nmess_z, MPI_DOUBLE, alldat->topo[KSUP], TAG_VEC, alldat->mpiCom, &req[6], alldat->rbuf[2], size);
  MyMPI_Irecv(nmess_z, MPI_DOUBLE, alldat->topo[KINF], TAG_VEC, alldat->mpiCom, &req[7], alldat->rbuf[3], size);

  for (int i = 0; i < 8; i++)
  {
    // printf("%d\n",req[i]);
    if (req[i] != 0)
    {
      // printf("wait1 %d\n",i);
      MPI_Wait(&req[i], &sta);

      // printf("wait2 %d\n",i);
    }
  }

  MyMPI_Decompress(alldat->RBUFYSUP, nmess_y, MPI_DOUBLE, alldat->topo[JSUP], TAG_VEC, alldat->mpiCom, &req[4], alldat->buf[0], alldat->rbuf[0], size);
  MyMPI_Decompress(alldat->RBUFYINF, nmess_y, MPI_DOUBLE, alldat->topo[JINF], TAG_VEC, alldat->mpiCom, &req[5], alldat->buf[1], alldat->rbuf[1], size);
  MyMPI_Decompress(alldat->RBUFZSUP, nmess_z, MPI_DOUBLE, alldat->topo[KSUP], TAG_VEC, alldat->mpiCom, &req[6], alldat->buf[2], alldat->rbuf[2], size);
  MyMPI_Decompress(alldat->RBUFZINF, nmess_z, MPI_DOUBLE, alldat->topo[KINF], TAG_VEC, alldat->mpiCom, &req[7], alldat->buf[3], alldat->rbuf[3], size);

  assert(ierr == 0);
  return (ierr);
}

// static int synchronous(solverData_t *alldat, double *Vec) {

//   //printf("sz %d\n",alldat->sz);

//   if(alldat->sz==0)
// 		return synchronous_norm(alldat,Vec);
// 	else
// 		if(alldat->sz==1) {

// 			return synchronous_sz(alldat,Vec);

// 		}
// 		else {
// 			printf("ERROR sz must be initialized\n");
// 			exit(0);
// 		}

// }

static int asynchronous_first_norm(solverData_t *alldat, double *Vec)
{
  int ierr, i;

  ierr = 0;

  ierr += synchronous_norm(alldat, Vec);

  for (i = 0; i < N4; i++)
  {
    if (alldat->vflags[i])
    {
      ierr += MPI_Issend(
          alldat->sendBuf[i], alldat->nmess[i], MPI_DOUBLE, alldat->topo[i],
          TAG_VEC, alldat->mpiCom, alldat->vecSend + i);

      ierr += MPI_Irecv(
          alldat->recvBuf[i], alldat->nmess[i], MPI_DOUBLE, alldat->topo[i],
          TAG_VEC, alldat->mpiCom, alldat->vecRecv + i);

       // printf("lalalalalaa %d %d\n",alldat->vecRecv+i,MPI_REQUEST_NULL);
    }
  }
//  exit(0);

  assert(ierr == 0);
  return (ierr);
}

static int asynchronous_first_sz(solverData_t *alldat, double *Vec)
{
  int ierr, i;

  ierr = 0;

  ierr += synchronous_sz(alldat, Vec);

  int size = 18 * (alldat->nx * alldat->ny) + 100;

  for (i = 0; i < N4; i++)
  {
    if (alldat->vflags[i])
    {
      // ierr += MPI_Isend(
      //     alldat->sendBuf[i], alldat->nmess[i], MPI_DOUBLE, alldat->topo[i],
      //     TAG_VEC, alldat->mpiCom, alldat->vecSend + i);

      // ierr += MPI_Irecv(
      //     alldat->recvBuf[i], alldat->nmess[i], MPI_DOUBLE, alldat->topo[i],
      //     TAG_VEC, alldat->mpiCom, alldat->vecRecv + i);

      MyMPI_Isend(alldat->sendBuf[i], alldat->nmess[i], MPI_DOUBLE, alldat->topo[i], 
            TAG_VEC, alldat->mpiCom, alldat->vecSend+i,alldat->sbuf[i],size);
			
			
			MyMPI_Irecv(alldat->nmess[i], MPI_DOUBLE, alldat->topo[i], 
            TAG_VEC, alldat->mpiCom, alldat->vecRecv+i,alldat->rbuf[i],size);
        
      //printf("lalalalalaa %d %d\n",alldat->vecRecv+i,MPI_REQUEST_NULL);

    }
  }

 // exit(0);

  assert(ierr == 0);
  return (ierr);
}

int asynchronousRecv_norm(solverData_t *alldat)
{
  int ierr, i, recv_flag;
  MPI_Status st;

  if (!alldat->async_flag)
    return (1);

  ierr = 0;

  for (i = 0; i < N4; i++)
  {
    if (alldat->vflags[i])
    {
      if (alldat->vecRecv[i] != MPI_REQUEST_NULL)
      {
        ierr += MPI_Test(alldat->vecRecv + i, &recv_flag, &st);
      }
      else
      {
        /* NOT REACHED ...in theory */
        assert(alldat->vecRecv[i] != MPI_REQUEST_NULL);
        recv_flag = 0;
      }

      if (recv_flag)
      {
        alldat->nrecv++;
        ierr += MPI_Irecv(
            alldat->recvBuf[i], alldat->nmess[i], MPI_DOUBLE, alldat->topo[i],
            TAG_VEC, alldat->mpiCom, alldat->vecRecv + i);
      }
    }
  }

  assert(ierr == 0);
  return (ierr);
}

int asynchronousRecv_sz(solverData_t *alldat)
{
  int ierr, i, recv_flag;
  MPI_Status st;

  if (!alldat->async_flag)
    return (1);

  ierr = 0;
  int size = 18 * (alldat->nx * alldat->ny) + 100;


 
       
 
  for (i = 0; i < N4; i++)
  {
    if (alldat->vflags[i])
    {

      //printf("LALALALALALAA %d %d\n",alldat->vecRecv[i] ,MPI_REQUEST_NULL);
      if (alldat->vecRecv[i] != MPI_REQUEST_NULL)
      {



        ierr += MPI_Test(alldat->vecRecv + i, &recv_flag, &st);


      }
      else
      {


         //printf("iciicicicicicicicicici\n");

        // /* NOT REACHED ...in theory */
        // assert(alldat->vecRecv[i] != MPI_REQUEST_NULL);
        recv_flag = 0;
      }

       

      if (recv_flag)
      {
        alldat->nrecv++;
        // ierr += MPI_Irecv(
        //     alldat->recvBuf[i], alldat->nmess[i], MPI_DOUBLE, alldat->topo[i],
        //     TAG_VEC, alldat->mpiCom, alldat->vecRecv + i);

        //printf("aeazeazeaaaaaaaaaaaaaaaaaaaaaaa\n");

       

        MyMPI_Decompress(alldat->recvBuf[i], alldat->nmess[i], MPI_DOUBLE, alldat->topo[i],
             TAG_VEC, alldat->mpiCom, alldat->vecRecv+i, alldat->buf[i],alldat->rbuf[i],size);
	

				
 
        

				MyMPI_Irecv(alldat->nmess[i], MPI_DOUBLE, alldat->topo[i], TAG_VEC, 
              alldat->mpiCom, alldat->vecRecv+i,alldat->rbuf[i],size);
	
         


      }
    }
  }

 

  assert(ierr == 0);
  return (ierr);
}

static int asynchronous_pack_isend_norm(solverData_t *alldat, double *Vec, int i)
{
  int ierr;

  if (!alldat->async_flag)
    return (1);

  ierr = 0;

  all_pack(alldat->pack_i[i][0], alldat->pack_i[i][1],
           Vec + alldat->pack_i[i][2],
           alldat->pack_i[i][3], alldat->pack_i[i][4],
           alldat->sendBuf[i]);



  ierr += MPI_Isend(
      alldat->sendBuf[i], alldat->nmess[i], MPI_DOUBLE, alldat->topo[i],
      TAG_VEC, alldat->mpiCom, alldat->vecSend + i);

   		


  assert(ierr == 0);
  return (ierr);
}

static int asynchronous_pack_isend_sz(solverData_t *alldat, double *Vec, int i)
{
  int ierr;

  if (!alldat->async_flag)
    return (1);

  ierr = 0;

  all_pack(alldat->pack_i[i][0], alldat->pack_i[i][1],
           Vec + alldat->pack_i[i][2],
           alldat->pack_i[i][3], alldat->pack_i[i][4],
           alldat->sendBuf[i]);


  
  
  int size = 18 * (alldat->nx * alldat->ny) + 100;


  // ierr += MPI_Isend(
  //     alldat->sendBuf[i], alldat->nmess[i], MPI_DOUBLE, alldat->topo[i],
  //     TAG_VEC, alldat->mpiCom, alldat->vecSend + i);

  mympi_use_ssend = sz_ssend;
  MyMPI_Isend(alldat->sendBuf[i], alldat->nmess[i], MPI_DOUBLE, alldat->topo[i], 
            TAG_VEC, alldat->mpiCom, alldat->vecSend+i,alldat->sbuf[i],size);
  mympi_use_ssend = 0;
	


  assert(ierr == 0);
  return (ierr);
}



int asynchronousSend_norm(solverData_t *alldat, double *Vec, int i)
{
  int ierr, send_flag;
  MPI_Status st;

  if (!alldat->async_flag)
    return (1);

  ierr = 0;

  if (alldat->vflags[i])
  {
    int ST_work_or_rest;

    ST_work_or_rest = alldat->state == ST_WORK || alldat->state == ST_REST;

    if (alldat->vecSend[i] != MPI_REQUEST_NULL)
    {
      if (alldat->state == ST_REST)
      {
        /* rev2 (07/12/2026) : attente de la fin du dernier envoi en continuant a traiter les receptions
           (un MPI_Wait bloquant pouvait interbloquer deux voisins passant en ST_REST en meme temps) */
        do
        {
          ierr += MPI_Test(alldat->vecSend + i, &send_flag, &st);
          if (!send_flag)
          {
            ierr += asynchronousRecv_norm(alldat);
            /* arret global deja decide : le voisin peut etre dans asyncFinalize, on sort (l'envoi sera purge) */
            ierr += MPI_Test(&alldat->stopRecv, &alldat->stop_flag, &st);
            if (alldat->stop_flag)
              break;
          }
        } while (!send_flag);
      }
      else
      {
        ierr += MPI_Test(alldat->vecSend + i, &send_flag, &st);
      }
    }
    else
    {
      if (ST_work_or_rest)
      {

        ierr += asynchronous_pack_isend_norm(alldat, Vec, i);
      }
      send_flag = 0;
    }

    if (send_flag)
      alldat->nsend++;

    if (send_flag && ST_work_or_rest)
    {
      ierr += asynchronous_pack_isend_norm(alldat, Vec, i);
    }
  }

  assert(ierr == 0);
  return (ierr);
}

int asynchronousSend_sz(solverData_t *alldat, double *Vec, int i)
{
  int ierr, send_flag;
  MPI_Status st;

  if (!alldat->async_flag)
    return (1);

  ierr = 0;

  if (alldat->vflags[i])
  {
    int ST_work_or_rest;

    ST_work_or_rest = alldat->state == ST_WORK || alldat->state == ST_REST;

    if (alldat->vecSend[i] != MPI_REQUEST_NULL)
    {
      if (alldat->state == ST_REST)
      {
        /* rev2 (07/12/2026) : attente de la fin du dernier envoi en continuant a traiter les receptions
           (un MPI_Wait bloquant pouvait interbloquer deux voisins passant en ST_REST en meme temps) */
        do
        {
          ierr += MPI_Test(alldat->vecSend + i, &send_flag, &st);
          if (!send_flag)
          {
            ierr += asynchronousRecv_sz(alldat);
            /* arret global deja decide : le voisin peut etre dans asyncFinalize, on sort (l'envoi sera purge) */
            ierr += MPI_Test(&alldat->stopRecv, &alldat->stop_flag, &st);
            if (alldat->stop_flag)
              break;
          }
        } while (!send_flag);
      }
      else
      {
        ierr += MPI_Test(alldat->vecSend + i, &send_flag, &st);
      }
    }
    else
    {
      if (ST_work_or_rest)
      {
        ierr += asynchronous_pack_isend_sz(alldat, Vec, i);
      }
      send_flag = 0;
    }

    if (send_flag)
      alldat->nsend++;

    if (send_flag && ST_work_or_rest)
    {
      ierr += asynchronous_pack_isend_sz(alldat, Vec, i);
    }
  }

  assert(ierr == 0);
  return (ierr);
}

int synchroVec_2_norm(solverData_t *alldat, double *Vec, int force_sync)
{
  int ierr, i;

  ierr = 0;

  if (alldat->async_flag && !force_sync)
  {
    if (alldat->initbuf)
    {
      ierr += asynchronous_first_norm(alldat, Vec);
      alldat->initbuf = 0;
    }
 
    for (i = 0; i < N4; i++)
    {
      ierr += asynchronousSend_norm(alldat, Vec, i);
      /* more recv than send */
      ierr += asynchronousRecv_norm(alldat);
    }
  }
  else
  {
    ierr += synchronous_norm(alldat, Vec);
  }

  // printf("ici %d ierr %d\n",alldat->async_flag,ierr);

  // assert(ierr == 0);
  return (ierr);
}

int synchroVec_2_sz(solverData_t *alldat, double *Vec, int force_sync)
{
  int ierr, i;

  ierr = 0;

  if (alldat->async_flag && !force_sync)
  {
    if (alldat->initbuf)
    {
      ierr += asynchronous_first_sz(alldat, Vec);
      alldat->initbuf = 0;

      
    }


    for (i = 0; i < N4; i++)
    {
      ierr += asynchronousSend_sz(alldat, Vec, i);
      /* more recv than send */
      
      ierr += asynchronousRecv_sz(alldat);
      
    }
    
  }
  else
  {
    ierr += synchronous_sz(alldat, Vec);
  }

  // printf("ici %d ierr %d\n",alldat->async_flag,ierr);

  // assert(ierr == 0);
  return (ierr);
}

int synchroVec_2(solverData_t *alldat, double *Vec, int force_sync)
{
  if (alldat->sz == 0)
    return synchroVec_2_norm(alldat, Vec, force_sync);
  else if (alldat->sz == 1)
  {

    return synchroVec_2_sz(alldat, Vec, force_sync);
  }
  else
  {
    printf("ERROR sz must be initialized\n");
    exit(0);
  }
}

int asyncFinalize(solverData_t *alldat)
{
  int ierr, i;
  MPI_Status st;

  if (!alldat->async_flag)
    return (1);

  ierr = 0;

  ierr += MPI_Barrier(alldat->mpiCom);
  /*
   * Purge and restart all recvs in order to
   * avoid possible deadlock in send cancellation
   */
  for (i = 0; i < N4; i++)
  {
    if (alldat->vflags[i])
    {
      if (alldat->vecRecv[i] != MPI_REQUEST_NULL)
      {
        ierr += MPI_Cancel(alldat->vecRecv + i);
        ierr += MPI_Wait(alldat->vecRecv + i, &st);
      }
      if (alldat->sz == 1)  /* rev2 (07/12/2026) : un message compresse en vol peut depasser nmess doubles */
        MyMPI_Irecv(alldat->nmess[i], MPI_DOUBLE, alldat->topo[i], TAG_VEC,
                    alldat->mpiCom, alldat->vecRecv + i, alldat->rbuf[i], 18 * (alldat->nx * alldat->ny) + 100);
      else
        ierr += MPI_Irecv(
            alldat->recvBuf[i], alldat->nmess[i], MPI_DOUBLE, alldat->topo[i],
            TAG_VEC, alldat->mpiCom, alldat->vecRecv + i);
    }
  }
  ierr += MPI_Barrier(alldat->mpiCom);
  /*
   * Send cancellation
   */
  for (i = 0; i < N4; i++)
  {
    int flag;

    if (alldat->vflags[i])
    {
      if (alldat->vecSend[i] != MPI_REQUEST_NULL)
      {
        ierr += MPI_Test(alldat->vecSend + i, &flag, &st);
        if (!flag)
        {
          printf("\nWARNING : send cancel may deadlock (rank=%i,i=%i)\n",
                 alldat->rank, i);
          ierr += MPI_Cancel(alldat->vecSend + i);
          ierr += MPI_Wait(alldat->vecSend + i, &st);
        }
      }
    }
  }
  ierr += MPI_Barrier(alldat->mpiCom);
  /*
   * Recv cancellation
   */
  for (i = 0; i < N4; i++)
  {
    if (alldat->vflags[i])
    {
      if (alldat->vecRecv[i] != MPI_REQUEST_NULL)
      {
        ierr += MPI_Cancel(alldat->vecRecv + i);
        ierr += MPI_Wait(alldat->vecRecv + i, &st);
      }
    }
  }
  ierr += MPI_Barrier(alldat->mpiCom);
  /*
   * Token cleaning
   */
  if (alldat->tokRecv != MPI_REQUEST_NULL)
  {
    ierr += MPI_Cancel(&alldat->tokRecv);
    ierr += MPI_Wait(&alldat->tokRecv, &st);
  }

  assert(ierr == 0);
  return (ierr);
}

/*
 * Produit matrice vecteur
 */

static void x_mv(int n, double *AL, double *AD, double *AU,
                 double *X, double *Y)
{
  int i;

  i = 0;
  Y[i] = AD[i] * X[i] + AU[i] * X[i + 1];

  for (i = 1; i < n - 1; i++)
  {
    Y[i] = AL[i] * X[i - 1] + AD[i] * X[i] + AU[i] * X[i + 1];
  }

  i = n - 1;
  Y[i] = AL[i] * X[i - 1] + AD[i] * X[i];
}

static void yz_offdiag(int n, double *AL, double *AU,
                       double *X, double *Y, int incr)
{
  int i, is;

  i = 0;
  is = 0;
  Y[is] += AU[is] * X[is + incr];

  for (i = 1, is = incr; i < n - 1; i++, is += incr)
  {
    Y[is] += AL[is] * X[is - incr] + AU[is] * X[is + incr];
  }

  i = n - 1;
  is = i * incr;
  Y[is] += AL[is] * X[is - incr];
}

void buff_mv(int n1, int n2, double *res, double *a_line,
             int incr1, int incr2, double *buf)
{
  int p, nbuf, i1, i2, ofs, i1s;

  nbuf = n1 * n2;
  i1 = i2 = 0;
  ofs = 0;
  i1s = 0;
  for (p = 0; p < nbuf; p++)
  {
    res[i1s + ofs] += a_line[i1s + ofs] * buf[p];

    if (++i1 < n1)
    {
      i1s += incr1;
    }
    else
    {
      if (++i2 < n2)
      {
        ofs += incr2;
      }
      else
      {
        i2 = 0;
        ofs = 0;
        assert(p == nbuf - 1);
      }
      i1 = 0;
      i1s = 0;
    }
  }
}

int matVecParallele(solverData_t *alldat, double *A, double *X, double *Y,
                    int force_sync)
{
  int ofs, nnn, dim[3], i, j, k;

  nnn = alldat->nnn_par;
  dim[0] = alldat->nx;
  dim[1] = alldat->ny;
  dim[2] = alldat->nz;

  for (k = 0; k < dim[2]; k++)
  {
    for (j = 0; j < dim[1]; j++)
    {
      ofs = dim[0] * (k * dim[1] + j);
      x_mv(dim[0], A + MAT_GAU * nnn + ofs, A + MAT_CEN * nnn + ofs,
           A + MAT_DRO * nnn + ofs, X + ofs, Y + ofs);
    }
  }

  for (k = 0; k < dim[2]; k++)
  {
    for (i = 0; i < dim[0]; i++)
    {
      ofs = dim[0] * (k * dim[1]) + i;
      yz_offdiag(dim[1], A + MAT_ARR * nnn + ofs, A + MAT_AVN * nnn + ofs,
                 X + ofs, Y + ofs, dim[0]);
    }
  }

  for (j = 0; j < dim[1]; j++)
  {
    for (i = 0; i < dim[0]; i++)
    {
      ofs = dim[0] * (j) + i;
      yz_offdiag(dim[2], A + MAT_BAS * nnn + ofs, A + MAT_HAU * nnn + ofs,
                 X + ofs, Y + ofs, dim[0] * dim[1]);
    }
  }

  synchroVec_2(alldat, X, force_sync);

  if (alldat->vflags[JINF])
  {
    buff_mv(dim[0], dim[2], Y, A + MAT_ARR * nnn,
            1, dim[0] * dim[1], alldat->RBUFYINF);
  }
  if (alldat->vflags[JSUP])
  {
    ofs = dim[0] * (dim[1] - 1);
    buff_mv(dim[0], dim[2], Y + ofs, A + MAT_AVN * nnn + ofs,
            1, dim[0] * dim[1], alldat->RBUFYSUP);
  }
  if (alldat->vflags[KINF])
  {
    buff_mv(dim[0], dim[1], Y, A + MAT_BAS * nnn,
            1, dim[0], alldat->RBUFZINF);
  }
  if (alldat->vflags[KSUP])
  {
    ofs = dim[0] * dim[1] * (dim[2] - 1);
    buff_mv(dim[0], dim[1], Y + ofs, A + MAT_HAU * nnn + ofs,
            1, dim[0], alldat->RBUFZSUP);
  }

  return (0);
}

/*
 * Residu
 */

double residuParallele(solverData_t *alldat, double *A, double *X, double *B,
                       double *R, double *tmp, int force_sync)
{
  /*
   * synchro deplace dans matVec
   */
  matVecParallele(alldat, A, X, tmp, force_sync);
  my_dcpy(alldat->nnn_par, B, R);
  my_daxpy(alldat->nnn_par, -1., tmp, 1, R, 1);

  return (my_dnrminf(alldat->nnn_par, R, 1));
}

double residuParallele_w(solverData_t *alldat, double *A, double *X, double *B,
                         double *R, double *tmp, int force_sync, double *weight)
{
  /*
   * synchro deplace dans matVec
   */
  matVecParallele(alldat, A, X, tmp, force_sync);
  my_dcpy(alldat->nnn_par, B, R);
  my_daxpy(alldat->nnn_par, -1., tmp, 1, R, 1);

  return (my_dnrminf_w(alldat->nnn_par, R, 1, weight));
}

/*
 * Instrumentation
 */

void setNRelax(solverData_t *alldat, int n_relax)
{
  assert(alldat->rank < alldat->ncpu);

  alldat->relax_tab[alldat->rank] = n_relax;
}

void makeReport(solverData_t *alldat, char *keyword)
{
  int j, total;
  char bye[1048576], buff[4096];
  double loc[5] = {sz_bytes_raw, sz_bytes_comp, sz_t_comp, sz_t_decomp, (double)sz_nmsg};
  double sum[5], mx[3] = {sz_t_comp + sz_t_decomp, t_compute, sz_err_max}, mxr[3];

  MPI_Reduce(loc, sum, 5, MPI_DOUBLE, MPI_SUM, 0, alldat->mpiCom);
  MPI_Reduce(mx, mxr, 3, MPI_DOUBLE, MPI_MAX, 0, alldat->mpiCom);

  if (alldat->rank == 0)
  {
    strcpy(bye, "");

    sprintf(buff, "*** execution report for %s ***\n", keyword);
    strcat(bye, buff);
    sprintf(buff, "*** NCPU = %i - %s Algorithms ***\n", alldat->ncpu,
            (alldat->async_flag ? "Asynchronous" : "Synchronous or Sequential"));
    strcat(bye, buff);
    sprintf(buff, "*** nx=%i ny=%i nz=%i ***\n", alldat->nx_glob, alldat->ny_glob,
            alldat->nz_glob);
    strcat(bye, buff);
    sprintf(buff, "*** size = %i ***\n", alldat->nnn_glob);
    strcat(bye, buff);
    if (alldat->async_flag)
    {
      sprintf(buff, "* %i turns of token (threshold = %i)\n",
              alldat->nturn, alldat->nturn_max);
    }
    else
    {
      sprintf(buff, "* %i calls to all_reduce (max = %i)\n",
              alldat->nturn, alldat->nturn_max);
    }
    strcat(bye, buff);
    sprintf(buff, "* final residual = %4.3e\n", alldat->final_residual);
    strcat(bye, buff);
    if (alldat->sz && sum[4] > 0)
    {
      sprintf(buff, "* SZ : %ld messages, raw %.0f bytes, compressed %.0f bytes, ratio = %.2f, mean compressed message = %.0f bytes\n",
              (long)sum[4], sum[0], sum[1], sum[0] / sum[1], sum[1] / sum[4]);
      strcat(bye, buff);
      sprintf(buff, "* SZ : total compress time = %.3f s, decompress time = %.3f s (max per rank compress+decompress = %.3f s)\n",
              sum[2], sum[3], mxr[0]);
      strcat(bye, buff);
      if (sz_check)
      {
        sprintf(buff, "* SZ : max actual compression error over all messages = %.3e\n", mxr[2]);
        strcat(bye, buff);
      }
    }
    sprintf(buff, "* local update (compute) time, max over ranks = %.3f s\n", mxr[1]);
    strcat(bye, buff);

    MPI_Gather(alldat->relax_tab + alldat->rank, 1, MPI_INT,
               alldat->relax_tab, 1, MPI_INT, 0, alldat->mpiCom);

    total = 0;
    for (j = 0; j < alldat->ncpu; j++)
    {
      sprintf(buff, "* cpu rank %i : %i relaxations\n", j, alldat->relax_tab[j]);
      strcat(bye, buff);
      total += alldat->relax_tab[j];
    }
    sprintf(buff, "* relaxations : total = %i ; mean = %i\n\n", total,
            total / alldat->ncpu);
    strcat(bye, buff);

    alldat->total_relax = total;

    printf("%s\n", bye);
  }
  else
  {
    MPI_Gather(alldat->relax_tab + alldat->rank, 1, MPI_INT,
               alldat->relax_tab, 1, MPI_INT, 0, alldat->mpiCom);
  }
}

/*
 * Resolution
 */

static void x_fact(int n, double *AL, double *AD, double *AU,
                   double *TL, double *TD)
{
  int i;
  double tmp;

  i = 0;
  TD[i] = AD[i];
  TL[i] = 0.0;

  for (i = 1; i < n; i++)
  {
    tmp = AL[i] / TD[i - 1];
    TD[i] = AD[i] - tmp * AU[i - 1];
    TL[i] = tmp;
  }
  for (i = 0; i < n; i++)
  {
    TD[i] = 1.0 / TD[i];
  }
}

void buff_tweek(int n1, int n2, double *rhs, double *a_line,
                int incr1, int incr2, double *buf)
{
  int p, nbuf, i1, i2, ofs, i1s;

  nbuf = n1 * n2;
  i1 = i2 = 0;
  ofs = 0;
  i1s = 0;
  for (p = 0; p < nbuf; p++)
  {
    rhs[i1s + ofs] -= a_line[i1s + ofs] * buf[p];

    if (++i1 < n1)
    {
      i1s += incr1;
    }
    else
    {
      if (++i2 < n2)
      {
        ofs += incr2;
      }
      else
      {
        i2 = 0;
        ofs = 0;
        assert(p == nbuf - 1);
      }
      i1 = 0;
      i1s = 0;
    }
  }
}

void my_dpartmv(int n, double a, double *mat, int sm, double *x, int sx,
                double *y, int sy)
{
  int i, isx, isy, ism;

  for (i = 0, isx = 0, isy = 0, ism = 0; i < n; i++, isx += sx, isy += sy, ism += sm)
  {
    y[isy] += a * mat[ism] * x[isx];
  }
}

static void x_invproj(int n, double *TL, double *TD, double *AU,
                      double *X, double *B)
{
  int i;

  i = 0;

  for (i = 1; i < n; i++)
  {
    B[i] = B[i] - TL[i] * B[i - 1];
  }

  i = n - 1;
  X[i] = B[i] * TD[i];
  if (X[i] < 0.0)
    X[i] = 0.0;
  for (i = n - 2; i >= 0; i--)
  {
    X[i] = (B[i] - AU[i] * X[i + 1]) * TD[i];
    if (X[i] < 0.0)
      X[i] = 0.0;
  }
}

static void x_inv(int n, double *TL, double *TD, double *AU,
                  double *X, double *B)
{
  int i;

  i = 0;

  for (i = 1; i < n; i++)
  {
    B[i] = B[i] - TL[i] * B[i - 1];
  }

  i = n - 1;
  X[i] = B[i] * TD[i];
  for (i = n - 2; i >= 0; i--)
  {
    X[i] = (B[i] - AU[i] * X[i + 1]) * TD[i];
  }
}

double diam_miellou(solverData_t *alldat, double *u_old, double *u_new, double *weight)
{
  int nnn, i, j, k, dim[3], p, ofs;
  double *w_inf, *w_sup, tmp_diam, diff_w, buf_val;

  nnn = alldat->nnn_par;
  dim[0] = alldat->nx;
  dim[1] = alldat->ny;
  dim[2] = alldat->nz;
  w_inf = calloc(nnn, sizeof(double));
  w_sup = calloc(nnn, sizeof(double));

  for (i = 0; i < nnn; i++)
  {
    if (u_old[i] < u_new[i])
    {
      w_inf[i] = u_old[i];
      w_sup[i] = u_new[i];
    }
    else
    {
      w_inf[i] = u_new[i];
      w_sup[i] = u_old[i];
    }
  }

  /*
  if(alldat->vflags[JINF]) {
    p = 0;
    for(k=0; k<dim[2]; k++) {
      for(i=0; i<dim[0]; i++) {
  buf_val = alldat->SBUFYINF[p++];
  ofs = i + k*dim[0]*dim[1];
  w_inf[ofs] = ( w_inf[ofs] < buf_val ? w_inf[ofs] : buf_val);
  w_sup[ofs] = ( w_sup[ofs] > buf_val ? w_sup[ofs] : buf_val);
      }
    }
  }
  if(alldat->vflags[JSUP]) {
    p = 0;
    for(k=0; k<dim[2]; k++) {
      for(i=0; i<dim[0]; i++) {
  buf_val = alldat->SBUFYSUP[p++];
  ofs = i + (dim[1]-1)*dim[0] + k*dim[0]*dim[1];
  w_inf[ofs] = ( w_inf[ofs] < buf_val ? w_inf[ofs] : buf_val);
  w_sup[ofs] = ( w_sup[ofs] > buf_val ? w_sup[ofs] : buf_val);
      }
    }
  }
  if(alldat->vflags[KINF]) {
    p = 0;
    for(j=0; j<dim[1]; j++) {
      for(i=0; i<dim[0]; i++) {
  buf_val = alldat->SBUFZINF[p++];
  ofs = i + j*dim[0];
  w_inf[ofs] = ( w_inf[ofs] < buf_val ? w_inf[ofs] : buf_val);
  w_sup[ofs] = ( w_sup[ofs] > buf_val ? w_sup[ofs] : buf_val);
      }
    }
  }
  if(alldat->vflags[KSUP]) {
    p = 0;
    for(j=0; j<dim[1]; j++) {
      for(i=0; i<dim[0]; i++) {
  buf_val = alldat->SBUFZSUP[p++];
  ofs = i + j*dim[0] + (dim[2]-1)*dim[0]*dim[1];
  w_inf[ofs] = ( w_inf[ofs] < buf_val ? w_inf[ofs] : buf_val);
  w_sup[ofs] = ( w_sup[ofs] > buf_val ? w_sup[ofs] : buf_val);
      }
    }
  }
  */

  tmp_diam = 0.0;
  for (i = 0; i < nnn; i++)
  {
    double abs_w = DBL_EPSILON + (weight[i] >= 0.0 ? weight[i] : -weight[i]);
    diff_w = (w_sup[i] - w_inf[i]) / abs_w;
    tmp_diam = (diff_w > tmp_diam ? diff_w : tmp_diam);
  }

  free(w_inf);
  free(w_sup);
  return (tmp_diam);
}

double diam_mixte(solverData_t *alldat, double *u_old, double *u_new, double *weight, double relatif, double absolu)
{
  int nnn, i, j, k, dim[3], p, ofs;
  double *w_inf, *w_sup, tmp_diam, diff_w, buf_val;

  nnn = alldat->nnn_par;
  dim[0] = alldat->nx;
  dim[1] = alldat->ny;
  dim[2] = alldat->nz;
  w_inf = calloc(nnn, sizeof(double));
  w_sup = calloc(nnn, sizeof(double));

  for (i = 0; i < nnn; i++)
  {
    if (u_old[i] < u_new[i])
    {
      w_inf[i] = u_old[i];
      w_sup[i] = u_new[i];
    }
    else
    {
      w_inf[i] = u_new[i];
      w_sup[i] = u_old[i];
    }
  }

  /*
  if(alldat->vflags[JINF]) {
    p = 0;
    for(k=0; k<dim[2]; k++) {
      for(i=0; i<dim[0]; i++) {
  buf_val = alldat->SBUFYINF[p++];
  ofs = i + k*dim[0]*dim[1];
  w_inf[ofs] = ( w_inf[ofs] < buf_val ? w_inf[ofs] : buf_val);
  w_sup[ofs] = ( w_sup[ofs] > buf_val ? w_sup[ofs] : buf_val);
      }
    }
  }
  if(alldat->vflags[JSUP]) {
    p = 0;
    for(k=0; k<dim[2]; k++) {
      for(i=0; i<dim[0]; i++) {
  buf_val = alldat->SBUFYSUP[p++];
  ofs = i + (dim[1]-1)*dim[0] + k*dim[0]*dim[1];
  w_inf[ofs] = ( w_inf[ofs] < buf_val ? w_inf[ofs] : buf_val);
  w_sup[ofs] = ( w_sup[ofs] > buf_val ? w_sup[ofs] : buf_val);
      }
    }
  }
  if(alldat->vflags[KINF]) {
    p = 0;
    for(j=0; j<dim[1]; j++) {
      for(i=0; i<dim[0]; i++) {
  buf_val = alldat->SBUFZINF[p++];
  ofs = i + j*dim[0];
  w_inf[ofs] = ( w_inf[ofs] < buf_val ? w_inf[ofs] : buf_val);
  w_sup[ofs] = ( w_sup[ofs] > buf_val ? w_sup[ofs] : buf_val);
      }
    }
  }
  if(alldat->vflags[KSUP]) {
    p = 0;
    for(j=0; j<dim[1]; j++) {
      for(i=0; i<dim[0]; i++) {
  buf_val = alldat->SBUFZSUP[p++];
  ofs = i + j*dim[0] + (dim[2]-1)*dim[0]*dim[1];
  w_inf[ofs] = ( w_inf[ofs] < buf_val ? w_inf[ofs] : buf_val);
  w_sup[ofs] = ( w_sup[ofs] > buf_val ? w_sup[ofs] : buf_val);
      }
    }
  }
  */

  tmp_diam = 0.0;
  for (i = 0; i < nnn; i++)
  {
    double abs_w = absolu * (weight[i] >= 0.0 ? weight[i] : -weight[i]);
    double rel_w = relatif * (u_new[i] >= 0.0 ? u_new[i] : -u_new[i]);
    double mixte_w = DBL_EPSILON + (rel_w > abs_w ? rel_w : abs_w);
    diff_w = (w_sup[i] - w_inf[i]) / mixte_w;
    tmp_diam = (diff_w > tmp_diam ? diff_w : tmp_diam);
  }

  free(w_inf);
  free(w_sup);
  return (tmp_diam);
}

int solverSolve(solverData_t *alldat,
                double *matrix, double *x_n, double *rhs,
                int n_max, double tol, double *tmp1, double *tmp2,
                double *tmp3, double *tmp4)
{
  double r, r_loc, *line_rhs, diam_loc;
  int ofs, nnn, dim[3], j, k, ofs_x;
  int ierr, iter = 0, it_ext;

  if (alldat->rank == 0)
    printf("*** rank %i enters solveur_bgs ***\n", alldat->rank);

  nnn = alldat->nnn_par;
  dim[0] = alldat->nx;
  dim[1] = alldat->ny;
  dim[2] = alldat->nz;
  line_rhs = calloc(dim[0], sizeof(double));
  assert(line_rhs != NULL);

  switch (alldat->type_test)
  {
  case ARRET_STD:
    tol = alldat->tol_abs;
    break;
  case ARRET_JCM_ABSOLU:
    tol = alldat->tol_abs;
    break;
  case ARRET_JCM_RELATIF:
    tol = alldat->tol_rel;
    break;
  case ARRET_JCM_MIXTE:
    tol = 1.0;
    break;
  }

  diam_loc = r = r_loc = 2.0 * tol;
  assert(r >= tol && r_loc >= tol);
  ierr = 0;

  for (k = 0; k < dim[2]; k++)
  {
    for (j = 0; j < dim[1]; j++)
    {
      ofs = dim[0] * (k * dim[1] + j);
      x_fact(dim[0], matrix + MAT_GAU * nnn + ofs,
             matrix + MAT_CEN * nnn + ofs, matrix + MAT_DRO * nnn + ofs,
             tmp3 + ofs, tmp4 + ofs);
    }
  }

  // printf("%d\n",alldat->async_flag);

  if (alldat->async_flag)
  {
    ierr += asyncInit(alldat);
  }

  for (iter = 0; 1; iter += alldat->slide)
  {

    /*
    if(alldat->rank == 0)
  printf("\r** rank %i iter %i - ",alldat->rank,iter);
  */

    /*
     * le residu est calcule en premier
     *
     * x_n est implicitement synchronise dans le produit matrice vecteur
     * tmp1 peut re-servir ; tmp2 peut re-servir pour sauver x_n
     *
     */
    r_loc = residuParallele(alldat, matrix, x_n, rhs, tmp1, tmp2, 0);
    my_dcpy(nnn, x_n, tmp2);

    if (alldat->async_flag)
    {
      /*
       * State transition
       */
      switch (alldat->state)
      {
      case ST_WORK:
        if (diam_loc < tol || alldat->stopinfo[TOK_TURN] >= n_max || iter >= n_max)
          alldat->state = ST_REST;   /* rev2 : iter >= n_max = plafond d'iterations locales */
        break;
      case ST_REST:
        alldat->state = ST_SLEEP;
        break;
      case ST_SLEEP:
        if (diam_loc >= tol && alldat->stopinfo[TOK_TURN] < n_max && iter < n_max)
          alldat->state = ST_WORK;
        break;
      default:
        assert(alldat->state < N_STATE && alldat->state >= 0);
      }
      /*
       * Convergence procedure
       */
      ierr += tokenHandle(alldat, iter == 0, alldat->state == ST_SLEEP);
      ierr += getStopFlag(alldat);
      if (alldat->stop_flag)
        goto end_bgs_solver;
    }
    else
    {
      ierr += MPI_Allreduce(&diam_loc, &r, 1, MPI_DOUBLE, MPI_MAX, alldat->mpiCom);

      if (r < tol || iter >= n_max)
        goto end_bgs_solver;
    }

    /*
    if(alldat->rank == 0) {
      if(alldat->async_flag) printf("r_loc is %4.3e",r_loc);
      else printf("r is %4.3e",r);
      fflush(stdout);
    }
    */

    double t_c0 = MPI_Wtime();
    for (it_ext = 0; it_ext < alldat->slide; it_ext++)
    {
      /*
       * Preparation des seconds membres des blocs
       */
      my_dcpy(alldat->nnn_par, rhs, tmp1);
      /*
       * Prise en compte des domaines voisins
       *
       * x_n est synchronise, donc les RECVBUF contiennent les bonnes valeurs
       *
       */
      if (alldat->vflags[JINF])
      {
        buff_tweek(dim[0], dim[2], tmp1, matrix + MAT_ARR * nnn,
                   1, dim[0] * dim[1], alldat->RBUFYINF);
      }
      if (alldat->vflags[JSUP])
      {
        ofs = dim[0] * (dim[1] - 1);
        buff_tweek(dim[0], dim[2], tmp1 + ofs, matrix + MAT_AVN * nnn + ofs,
                   1, dim[0] * dim[1], alldat->RBUFYSUP);
      }
      if (alldat->vflags[KINF])
      {
        buff_tweek(dim[0], dim[1], tmp1, matrix + MAT_BAS * nnn,
                   1, dim[0], alldat->RBUFZINF);
      }
      if (alldat->vflags[KSUP])
      {
        ofs = dim[0] * dim[1] * (dim[2] - 1);
        buff_tweek(dim[0], dim[1], tmp1 + ofs, matrix + MAT_HAU * nnn + ofs,
                   1, dim[0], alldat->RBUFZSUP);
      }
      /*
       * Resolution tridiagonale et mise a jour x_n
       */
      for (k = 0; k < dim[2]; k++)
      {
        for (j = 0; j < dim[1]; j++)
        {
          ofs = dim[0] * (k * dim[1] + j);
          my_dcpy(dim[0], tmp1 + ofs, line_rhs);
          if (k > 0)
          {
            ofs_x = ofs - dim[0] * dim[1];
            my_dpartmv(dim[0], -1.0, matrix + MAT_BAS * nnn + ofs, 1,
                       x_n + ofs_x, 1, line_rhs, 1);
          }
          if (k < dim[2] - 1)
          {
            ofs_x = ofs + dim[0] * dim[1];
            my_dpartmv(dim[0], -1.0, matrix + MAT_HAU * nnn + ofs, 1,
                       x_n + ofs_x, 1, line_rhs, 1);
          }
          if (j > 0)
          {
            ofs_x = ofs - dim[0];
            my_dpartmv(dim[0], -1.0, matrix + MAT_ARR * nnn + ofs, 1,
                       x_n + ofs_x, 1, line_rhs, 1);
          }
          if (j < dim[1] - 1)
          {
            ofs_x = ofs + dim[0];
            my_dpartmv(dim[0], -1.0, matrix + MAT_AVN * nnn + ofs, 1,
                       x_n + ofs_x, 1, line_rhs, 1);
          }
          x_inv(dim[0], tmp3 + ofs, tmp4 + ofs, matrix + MAT_DRO * nnn + ofs,
                x_n + ofs, line_rhs);
          /*
          x_invproj(dim[0], tmp3 + ofs,tmp4 + ofs,matrix + MAT_DRO*nnn + ofs,
              x_n + ofs,line_rhs);
          */
        }
      }
    }
    t_compute += MPI_Wtime() - t_c0;
    // ici : x_n contient le nouvel itere et tmp2 contient l'ancien itere
    // les RBUFS* contiennent les composantes retardees des voisins
    // les vflags disent s'il y a vraiment un voisin
    // r_loc = my_dnrm2(nnn,tmp2,1);
    switch (alldat->type_test)
    {
    case ARRET_STD:
      // my_daxpy(nnn,-1.0,x_n,1,tmp2,1);
      // diam_loc = my_dnrminf_w(nnn,tmp2,1,alldat->weight);
      diam_loc = r_loc;
      break;
    case ARRET_JCM_ABSOLU:
      diam_loc = diam_miellou(alldat, tmp2, x_n, alldat->weight);
      break;
    case ARRET_JCM_RELATIF:
      diam_loc = diam_miellou(alldat, tmp2, x_n, x_n);
      break;
    case ARRET_JCM_MIXTE:
      diam_loc = diam_mixte(alldat, tmp2, x_n, alldat->weight, alldat->tol_rel,
                            alldat->tol_abs);
      break;
    }
    if (alldat->rank == 0)
    {
      printf("r_loc is %4.3e ; diam_loc is %4.3e\n", r_loc, diam_loc);
      fflush(stdout);
    }
  }

end_bgs_solver:
  if (alldat->async_flag)
  {
    ierr += asyncFinalize(alldat);
  }

  alldat->nturn_max = n_max;
  if (alldat->async_flag)
  {
    alldat->nturn = alldat->stopinfo[TOK_TURN];
  }
  else
  {
    alldat->nturn = iter;
  }
  setNRelax(alldat, iter + 1);
  /*
   * Final checkup
   */


/////////RAPH
//   alldat->sz = 0;
// MPI_Barrier(alldat->mpiCom);





  r_loc = residuParallele(alldat, matrix, x_n, rhs, tmp1, tmp2, 1);
  ierr += MPI_Allreduce(&r_loc, &r, 1, MPI_DOUBLE, MPI_MAX, alldat->mpiCom);
  alldat->final_residual = r;

  free(line_rhs);
  assert(ierr == 0);
  return (iter);
}

/*
 * Fonction -> tableau
 */

static int gridIJK_XYZ(solverData_t *alldat, int ijk[3], double xyz[3])
{
  int d, dim[3], p_ijk[3], g_dim[3];
  double hi[3], tmp;

  dim[0] = alldat->nx;
  dim[1] = alldat->ny;
  dim[2] = alldat->nz;
  g_dim[0] = alldat->nx_glob;
  g_dim[1] = alldat->ny_glob;
  g_dim[2] = alldat->nz_glob;
  for (d = 0; d < 3; d++)
  {
    tmp = (double)(g_dim[d] + 1);
    hi[d] = 1. / tmp;
  }
  p_ijk[0] = 0;
  p_ijk[1] = alldat->j0;
  p_ijk[2] = alldat->k0;
  for (d = 0; d < 3; d++)
  {
    if (ijk[d] < 0 || ijk[d] >= dim[d])
      return (1);
    xyz[d] = (double)(p_ijk[d] + ijk[d] + 1) * hi[d];
  }

  return (0);
}

void applyFuncParallel(solverData_t *alldat,
                       double (*dfunc)(double, double, double), double *Vec)
{
  int ijk[3], ofs, ierr;
  double xyz[3];

  for (ijk[2] = 0; ijk[2] < alldat->nz; ijk[2]++)
  {
    for (ijk[1] = 0; ijk[1] < alldat->ny; ijk[1]++)
    {
      ofs = alldat->nx * (ijk[2] * alldat->ny + ijk[1]);
      for (ijk[0] = 0; ijk[0] < alldat->nx; ijk[0]++)
      {
        ierr = gridIJK_XYZ(alldat, ijk, xyz);
        assert(ierr == 0);
        Vec[ofs + ijk[0]] = dfunc(xyz[0], xyz[1], xyz[2]);
      }
    }
  }
}

/*
 * Scatter en sous-domaines
 */

int solverScatter(solverData_t *alldat, double *source, double *buffer,
                  double *localout)
{
  int *sendcounts = NULL, *displs = NULL, i, j, k, tmp, ierr;

  if (alldat->rank == 0)
  {
    sendcounts = calloc(alldat->ncpu, sizeof(int));
    displs = calloc(alldat->ncpu, sizeof(int));

    for (i = 0; i < alldat->ncpu; i++)
    {
      int ny_cpu, nz_cpu;
      int iy = i % alldat->nby;
      int iz = i / alldat->nby;
      ny_cpu = alldat->ny_tab[iy];
      nz_cpu = alldat->nz_tab[iz];
      sendcounts[i] = alldat->nx * ny_cpu * nz_cpu;
    }
    tmp = 0;
    for (i = 0; i < alldat->ncpu; i++)
      tmp += sendcounts[i];
    assert(tmp == alldat->nnn_glob);

    displs[0] = 0;
    for (i = 1; i < alldat->ncpu; i++)
    {
      displs[i] = displs[i - 1] + sendcounts[i - 1];
    }
    tmp = displs[alldat->ncpu - 1] + sendcounts[alldat->ncpu - 1];
    assert(tmp == alldat->nnn_glob);

    tmp = 0;
    for (i = 0; i < alldat->ncpu; i++)
    {
      int ofs_cpu, ofs_glob;
      double *block_cpu = buffer + displs[i];
      int j0_cpu, k0_cpu, ny_cpu, nz_cpu;
      int iy = i % alldat->nby;
      int iz = i / alldat->nby;
      ny_cpu = alldat->ny_tab[iy];
      nz_cpu = alldat->nz_tab[iz];
      j0_cpu = alldat->j0_tab[iy];
      k0_cpu = alldat->k0_tab[iz];

      for (k = 0; k < nz_cpu; k++)
      {
        for (j = 0; j < ny_cpu; j++)
        {
          ofs_cpu = alldat->nx_glob * (ny_cpu * k + j);
          ofs_glob = alldat->nx_glob * (alldat->ny_glob * (k + k0_cpu) +
                                        (j + j0_cpu));
          my_dcpy(alldat->nx_glob, source + ofs_glob, block_cpu + ofs_cpu);
          tmp++;
        }
      }
    }
  }

  ierr = MPI_Scatterv(buffer, sendcounts, displs, MPI_DOUBLE,
                      localout, alldat->nnn_par, MPI_DOUBLE, 0, alldat->mpiCom);

  if (alldat->rank == 0)
  {
    free(sendcounts);
    free(displs);
  }

  return (0);
}

/*
 * Gather de sous-domaines
 */

int solverGather(solverData_t *alldat, double *localin, double *bufrecv,
                 double *dest)
{
  int *recvcounts = NULL, *displs = NULL, i, j, k, tmp, ierr;

  if (alldat->rank == 0)
  {
    recvcounts = calloc(alldat->ncpu, sizeof(int));
    displs = calloc(alldat->ncpu, sizeof(int));

    for (i = 0; i < alldat->ncpu; i++)
    {
      int ny_cpu, nz_cpu;
      int iy = i % alldat->nby;
      int iz = i / alldat->nby;
      ny_cpu = alldat->ny_tab[iy];
      nz_cpu = alldat->nz_tab[iz];
      recvcounts[i] = alldat->nx * ny_cpu * nz_cpu;
    }
    tmp = 0;
    for (i = 0; i < alldat->ncpu; i++)
      tmp += recvcounts[i];
    assert(tmp == alldat->nnn_glob);

    displs[0] = 0;
    for (i = 1; i < alldat->ncpu; i++)
    {
      displs[i] = displs[i - 1] + recvcounts[i - 1];
    }
    tmp = displs[alldat->ncpu - 1] + recvcounts[alldat->ncpu - 1];
    assert(tmp == alldat->nnn_glob);
  }

  ierr = MPI_Gatherv(localin, alldat->nnn_par, MPI_DOUBLE,
                     bufrecv, recvcounts, displs, MPI_DOUBLE, 0, alldat->mpiCom);

  if (alldat->rank == 0)
  {
    tmp = 0;
    for (i = 0; i < alldat->ncpu; i++)
    {
      int ofs_cpu, ofs_glob;
      double *block_cpu = bufrecv + displs[i];
      int j0_cpu, k0_cpu, ny_cpu, nz_cpu;
      int iy = i % alldat->nby;
      int iz = i / alldat->nby;
      ny_cpu = alldat->ny_tab[iy];
      nz_cpu = alldat->nz_tab[iz];
      j0_cpu = alldat->j0_tab[iy];
      k0_cpu = alldat->k0_tab[iz];

      for (k = 0; k < nz_cpu; k++)
      {
        for (j = 0; j < ny_cpu; j++)
        {
          ofs_cpu = alldat->nx_glob * (ny_cpu * k + j);
          ofs_glob = alldat->nx_glob * (alldat->ny_glob * (k + k0_cpu) +
                                        (j + j0_cpu));
          my_dcpy(alldat->nx_glob, block_cpu + ofs_cpu, dest + ofs_glob);
          tmp++;
        }
      }
    }
    free(recvcounts);
    free(displs);
  }
  return (0);
}


/*
 * rev2 : ecriture de la solution locale (pour comparer deux executions
 * ayant la meme decomposition) : fichier <prefix>_<rank>.bin
 * en-tete : 6 int (rank, nx, ny, nz, j0, k0) puis nnn_par doubles
 */
int solverDump(solverData_t *alldat, double *x_n, const char *prefix)
{
  char name[1024];
  int hdr[6] = {alldat->rank, alldat->nx, alldat->ny, alldat->nz, alldat->j0, alldat->k0};
  sprintf(name, "%s_%d.bin", prefix, alldat->rank);
  FILE *f = fopen(name, "wb");
  if (f == NULL) return (1);
  fwrite(hdr, sizeof(int), 6, f);
  fwrite(x_n, sizeof(double), alldat->nnn_par, f);
  fclose(f);
  return (0);
}

/* rev2 : lecture d'une solution initiale ecrite par solverDump (meme decomposition) */
int solverLoad(solverData_t *alldat, double *x_n, const char *prefix)
{
  char name[1024];
  int hdr[6];
  sprintf(name, "%s_%d.bin", prefix, alldat->rank);
  FILE *f = fopen(name, "rb");
  if (f == NULL) { fprintf(stderr, "cannot open %s\n", name); return (1); }
  if (fread(hdr, sizeof(int), 6, f) != 6) return (1);
  assert(hdr[1] == alldat->nx && hdr[2] == alldat->ny && hdr[3] == alldat->nz);
  if (fread(x_n, sizeof(double), alldat->nnn_par, f) != (size_t)alldat->nnn_par) return (1);
  fclose(f);
  return (0);
}
