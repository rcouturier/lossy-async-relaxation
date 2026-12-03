#ifndef CLUSTER_H
#define CLUSTER_H

extern int mk_cluster(MPI_Comm mpiEnv, int ncluster, MPI_Comm *cluster,
    int *i_cluster);

extern int mk_masters(MPI_Comm mpiEnv, MPI_Comm cluster, MPI_Comm *masters);

#endif
