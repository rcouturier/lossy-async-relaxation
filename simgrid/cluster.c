#include"common.h"

#include<mpi.h>

#include"cluster.h"


/*
 * Creation des clusters
 *
 * chaque processus construit son propre communicateur
 */

int mk_cluster(MPI_Comm mpiEnv, int ncluster, MPI_Comm *cluster,
    int *i_cluster)
{
  int ierr, envsize, *sizes, i, j, q, r, chk, rank, curr_rank;
  int color;

  ierr = MPI_Comm_size(mpiEnv,& envsize);
  if(envsize < ncluster) {
    printf("error : environment size (%i) ",envsize);
    printf("must be greater than number of cluster (%i)\n",ncluster);
    return(1);
  }
  assert(envsize >= ncluster);

  sizes = calloc(ncluster,sizeof(int));
  assert(sizes != NULL);

  q = envsize / ncluster;
  r = envsize % ncluster;
  assert(envsize == q*ncluster + r);
  assert(r < ncluster);

  for(i=0; i<ncluster; i++) {
    sizes[i] = q;
  }
  for(i=0; i<r; i++) {
    sizes[i] ++;
  }
  for(chk=0,i=0; i<ncluster; i++) {
    chk += sizes[i];
    //printf("taille cluster %i = %i\n",i,sizes[i]);
  }
  assert(chk == envsize);

  ierr = MPI_Comm_rank(mpiEnv,& rank);

  color = -1;
  curr_rank = 0;
  for(i=0; i<ncluster; i++) {
    for(j=0; j<sizes[i]; j++) {
      if(rank == curr_rank) {
	color = i;
      }
      curr_rank ++;
    }
  }
  assert(curr_rank == envsize);
  assert(color >= 0);

  //printf("rank = %i ; color = %i\n",rank,color);
  ierr = MPI_Comm_split(mpiEnv,color,0,cluster);
  *i_cluster = color;

  free(sizes);
  return(0);
}


/*
 * Creation du cluster des maitres
 */

int mk_masters(MPI_Comm mpiEnv, MPI_Comm cluster, MPI_Comm *masters)
{
  int ierr, rank, color;

  ierr = MPI_Comm_rank(cluster,& rank);
  if(rank == 0) {
    color = 0;
  } else {
    color = MPI_UNDEFINED;
  }
  ierr = MPI_Comm_split(mpiEnv,color,0,masters);

  return(0);
}
