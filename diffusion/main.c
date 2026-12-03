  #include"common.h"

  /*
  * MPI environment
  */

  #include<mpi.h>

  /*
  * Dependances developpeur
  */

  #include"solver-data.h"
  #include"cluster.h"
  #include"solver-api.h"
  #include"functions.h"
  #include"tep-subroutines.h"
  #include"sz.h"

  #define CL_DIRIC (0)


  static double dmax2(double x, double y)
  {
    if(x >= y) return(x);
    else return(y);
  }


  static void matrixLine_bckw(int n, double nu, double abc, double inv_h2, double inv_h, double alpha,
      double *A, int stride)
  {
    int i, p;

    assert(inv_h2 > 0.);
    assert(alpha > 0);

    p = 0;
    A[p] = 0.;

    for(i=1,p=stride; i<n; i++,p+=stride) {
      A[p] = -(nu*inv_h2 + dmax2(0.,abc)*inv_h)*alpha;
    }
  }


  static void matrixLine_forw(int n, double nu, double abc, double inv_h2, double inv_h, double alpha,
      double *A, int stride)
  {
    int i, p;

    assert(inv_h2 > 0.);
    assert(alpha > 0);

    for(i=0,p=0; i<n-1; i++,p+=stride) {
      A[p] = -(nu*inv_h2 + dmax2(0.,-abc)*inv_h)*alpha;
    }

    p = (n-1)*stride;
    A[p] = 0.;
  }


  static void matrixLine_diric(int n, double nu, double abc, double inv_h2, double inv_h, double alpha,
      double *A_bckw, double *A_forw, int stride)
  {
    int p;

    assert(inv_h2 > 0.);
    assert(alpha > 0);

    p = 0;
    A_bckw[p] = -(nu*inv_h2 + dmax2(0.,abc)*inv_h)*alpha;

    p = (n-1)*stride;
    A_forw[p] = -(nu*inv_h2 + dmax2(0.,-abc)*inv_h)*alpha;
  }


  int writeMatrix(int g_dim[3], int dim[3], double nu, double a, double b, double c,
      double *tmp1, double *tmp2, double *tmp3,
      double alpha, double lambda, int cl_type, double *matrix)
  {
    int ierr, nnn, i, j, k, ofs;
    double inv_hi2[3], inv_hi[3], d;

    ierr = 0;
    nnn = dim[0]*dim[1]*dim[2];

    for(i=0; i<3; i++) {
      /* 0 --- P0 --- P1 --- P2 --- 1 ; N = 3 */
      d = (double) (g_dim[i] + 1);
      /* h = 1/d    1/h^2 = d^2 */
      inv_hi[i] = (d);
      inv_hi2[i] = (d*d);
    }

    /* centre */
    my_dinit(nnn,lambda,tmp1,1);

    /* gauche droite */
    for(k=0; k<dim[2]; k++) {
      for(j=0; j<dim[1]; j++) {
        ofs = dim[0]*(j + dim[1]*k);
        matrixLine_bckw(dim[0],nu,a,inv_hi2[0],inv_hi[0],alpha,tmp2+ofs,1);
        matrixLine_forw(dim[0],nu,a,inv_hi2[0],inv_hi[0],alpha,tmp3+ofs,1);
      }
    }

    if(cl_type == CL_DIRIC) {
      for(k=0; k<dim[2]; k++) {
        for(j=0; j<dim[1]; j++) {
    ofs = dim[0]*(j + dim[1]*k);
    matrixLine_diric(dim[0],nu,a,inv_hi2[0],inv_hi[0],alpha,
        tmp2+ofs,tmp3+ofs,1);
        }
      }
    } else ierr = 1;
    my_dcpy(nnn,tmp2,matrix + MAT_GAU*nnn);
    my_dcpy(nnn,tmp3,matrix + MAT_DRO*nnn);

    /* centre */
    my_daxpy(nnn,-1.,tmp2,1,tmp1,1);
    my_daxpy(nnn,-1.,tmp3,1,tmp1,1);

    /* arriere avant */
    for(k=0; k<dim[2]; k++) {
      for(i=0; i<dim[0]; i++) {
        ofs = dim[0]*dim[1]*k + i;
        matrixLine_bckw(dim[1],nu,b,inv_hi2[1],inv_hi[1],alpha,tmp2+ofs,dim[0]);
        matrixLine_forw(dim[1],nu,b,inv_hi2[1],inv_hi[1],alpha,tmp3+ofs,dim[0]);
      }
    }

    if(cl_type == CL_DIRIC) {
      for(k=0; k<dim[2]; k++) {
        for(i=0; i<dim[0]; i++) {
    ofs = dim[0]*dim[1]*k + i;
    matrixLine_diric(dim[1],nu,b,inv_hi2[1],inv_hi[1],alpha,
        tmp2+ofs,tmp3+ofs,dim[0]);
        }
      }
    } else ierr = 1;
    my_dcpy(nnn,tmp2,matrix + MAT_ARR*nnn);
    my_dcpy(nnn,tmp3,matrix + MAT_AVN*nnn);

    /* centre */
    my_daxpy(nnn,-1.,tmp2,1,tmp1,1);
    my_daxpy(nnn,-1.,tmp3,1,tmp1,1);

    /* bas haut */
    for(j=0; j<dim[1]; j++) {
      for(i=0; i<dim[0]; i++) {
        ofs = dim[0]*j + i;
        matrixLine_bckw(dim[2],nu,c,inv_hi2[2],inv_hi[2],alpha,tmp2+ofs,
      dim[0]*dim[1]);
        matrixLine_forw(dim[2],nu,c,inv_hi2[2],inv_hi[2],alpha,tmp3+ofs,
      dim[0]*dim[1]);
      }
    }

    if(cl_type == CL_DIRIC) {
      for(j=0; j<dim[1]; j++) {
        for(i=0; i<dim[0]; i++) {
    ofs = dim[0]*j + i;
    matrixLine_diric(dim[2],nu,c,inv_hi2[2],inv_hi[2],alpha,
        tmp2+ofs,tmp3+ofs,dim[0]*dim[1]);
        }
      }
    } else ierr = 1;
    my_dcpy(nnn,tmp2,matrix + MAT_BAS*nnn);
    my_dcpy(nnn,tmp3,matrix + MAT_HAU*nnn);

    /* centre */
    my_daxpy(nnn,-1.,tmp2,1,tmp1,1);
    my_daxpy(nnn,-1.,tmp3,1,tmp1,1);

    /* centre */
    my_dcpy(nnn,tmp1,matrix + MAT_CEN*nnn);

    return(ierr);
  }


  int main(int argc, char **argv)
  {
    solverData_t _solver, *solver=& _solver;
    MPI_Comm cluster, masters;
    int ierr, ncpu, rank, ncluster, iter, rk_chk;
    int cluster_num;
    char message[1024];

    double *tmp1, *tmp2, *tmp3, *tmp4, *U_n, *A, *F_n;
    double convec, tic, toc;
    int dim[3], loc_dim[3], size, async, sz, type_test, special_w;
    int n_max = 1000000;          /* rev2 : plafond d'iterations (sync) / de tours de jeton (async) */
    char dump_prefix[1024] = "";  /* rev2 : prefixe des fichiers de sortie de la solution */
    char init_prefix[1024] = "";  /* rev2 : prefixe des fichiers de solution initiale */

  
    ierr = MPI_Init(& argc,& argv);
    ierr = MPI_Comm_size(MPI_COMM_WORLD,& ncpu);
    ierr = MPI_Comm_rank(MPI_COMM_WORLD,& rank);

    printf("main ; %i cpu ; rank %i\n",ncpu,rank);

    ncluster = 1;
    printf("ncluster = %i\n",ncluster);
    assert(ncluster > 0);

    ierr = mk_cluster(MPI_COMM_WORLD,ncluster,& cluster,& cluster_num);
    assert(ierr == 0);

    ierr = mk_masters(MPI_COMM_WORLD,cluster,& masters);
    if(masters != MPI_COMM_NULL) {
      ierr = MPI_Comm_rank(cluster,& rk_chk);
      assert(rk_chk == 0);
    }

  SZ_Init(NULL);
    

   // confparams_cpr->errorBoundMode = REL;
   // confparams_cpr->relBoundRatio= 1e-11;
    
    confparams_cpr->errorBoundMode = ABS;
   confparams_cpr->absErrBound= 1e-10;



    size = 60;
    async = 0;
    sz=0;
    solver->tol_abs=1e-5;

    type_test=0;
    special_w = 0;


    for(int i=1; i<argc; i++){

      printf("args %s\n",argv[i]);

      if(strncmp(argv[i],"size",4)==0)	size = atoi(&(argv[i][4]));	 	//rank of the process displaying messages 
      // if(strncmp(argv[i],"restart",7)==0)	restart = atoi(&(argv[i][7]));		//maximum number of the gmres's restarts in the Arnorldi process
      // if(strncmp(argv[i],"Emaxiter",8)==0)	Emaxiter = atoi(&(argv[i][8]));		//maximum number of outer-iterations
      // if(strncmp(argv[i],"Imaxiter",8)==0)	Imaxiter = atoi(&(argv[i][8]));		//maximum numebr of inner-iterations
      // if(strncmp(argv[i],"maxiter",7)==0)	maxiter = atoi(&(argv[i][7]));		//maximum number of iterations in classical gmres
      // if(strncmp(argv[i],"prec",4)==0)	precision = atof(&(argv[i][4]));	//tolerance threshold in classical gmres
      // if(strncmp(argv[i],"Eprec",5)==0)	Eprecision = atof(&(argv[i][5]));	//tolerance threshold for outer-iterations
      // if(strncmp(argv[i],"Iprec",5)==0)	Iprecision = atof(&(argv[i][5]));	//tolerance threshold for inner-iterations
      // if(strncmp(argv[i],"Nprec",5)==0)	Nprecision = atof(&(argv[i][5]));	//tolerance threshold for Newton iterations
      if(strncmp(argv[i],"async",5)==0)	async = atoi(&(argv[i][5]));			 	//flag to the asynchronous multisplitting
      // if(strncmp(argv[i],"NX",2)==0)		NX = atoi(&(argv[i][2]));	 	//Size of the problem on X axis
      // if(strncmp(argv[i],"NY",2)==0)		NY = atoi(&(argv[i][2]));	 	//Size of the problem on Y axis
      // if(strncmp(argv[i],"NZ",2)==0)		NZ = atoi(&(argv[i][2]));	 	//Size of the problem on Z axis
      if(strncmp(argv[i],"tol_abs",7)==0)	solver->tol_abs = atof(&(argv[i][7]));	 	//value on diagonal
      if(strncmp(argv[i],"tol_rel",7)==0)	solver->tol_rel = atof(&(argv[i][7]));	 	//value on diagonal
      if(strncmp(argv[i],"slide",5)==0)	solver->slide = atof(&(argv[i][5]));	 	//value on diagonal
      if(strncmp(argv[i],"special_w",9)==0)	special_w = atof(&(argv[i][9]));	 	//value on diagonal
      // if(strncmp(argv[i],"off",3)==0)		offdiag = atof(&(argv[i][3]));	 	//values on off-diagonal
      // if(strncmp(argv[i],"col",3)==0)		ColS = atoi(&(argv[i][3]));	 	//Size of matrix S
      // if(strncmp(argv[i],"cgprec",6)==0)	cgprec = atof(&(argv[i][6]));	 	//tolerance threshold for CGLS
      // if(strncmp(argv[i],"cgiter",6)==0)	iterations = atoi(&(argv[i][6]));	//maximum number of iterations for CGLS
      if(strncmp(argv[i],"sz",2)==0)	sz = atoi(&(argv[i][2]));	//maximum number of iterations for CGLS
      if(strncmp(argv[i],"stop",4)==0)	type_test = atoi(&(argv[i][4]));	//maximum number of iterations for CGLS
      if(strncmp(argv[i],"prec_sz_abs",11)==0)	confparams_cpr->absErrBound = atof(&(argv[i][11]));	//maximum number of iterations for CGLS
      if(strncmp(argv[i],"nmax",4)==0)	n_max = atoi(&(argv[i][4]));
      if(strncmp(argv[i],"dump",4)==0)	strncpy(dump_prefix,&(argv[i][4]),1000);
      if(strncmp(argv[i],"init",4)==0)	strncpy(init_prefix,&(argv[i][4]),1000);
      if(strncmp(argv[i],"checksz",7)==0)	sz_check = atoi(&(argv[i][7]));
      if(strncmp(argv[i],"ssend",5)==0)	sz_ssend = atoi(&(argv[i][5]));
      if(strncmp(argv[i],"syncnb",6)==0)	sync_nb = atoi(&(argv[i][6]));
    }

    

  printf("prec %e\n",confparams_cpr->absErrBound);
  



    assert(size > 0);
    if(ncpu == 1) async = 0;


    
    // if(argc > 3) {
    //   sscanf(argv[3],"%i",& type_test);
    // } else type_test = 0;
    // assert(type_test >= 0 && type_test <= 3);

    dim[0] = size;
    dim[1] = size;
    dim[2] = size;
    sprintf(message,"solver on cluster %i",cluster_num);
    ierr = solverInit(solver,cluster,dim[0],dim[1],dim[2],async,sz,message);
    assert(ierr == 0);
    assert(solver->ncpu == 1 || solver->nnn_par < solver->nnn_glob);

    solver->weight = calloc(solver->nnn_par,sizeof(double));

    solver->type_test = type_test;


    switch(solver->type_test) {
    case ARRET_STD:
      // assert(argc > 4);
      // sscanf(argv[4],"%lf",& solver->tol_abs);
      assert(solver->tol_abs > 0);
      //solver->slide = 1;
      //solver->tol_rel = 0.0;
      
      // if(argc > 5) {
      //   sscanf(argv[5],"%i",& special_w);
      // }
      if(special_w) applyFuncParallel(solver,vec_propre,solver->weight);
      else applyFuncParallel(solver,uniforme,solver->weight);
      break;
    case ARRET_JCM_ABSOLU:
      assert(argc > 5);
      //sscanf(argv[4],"%lf",& solver->tol_abs);
      assert(solver->tol_abs > 0);
      //sscanf(argv[5],"%i",& solver->slide);
      assert(solver->slide >= 1);
      //solver->tol_rel = 0.0;
      //special_w = 0;
      // if(argc > 6) {
      //   sscanf(argv[6],"%i",& special_w);
      // }
      if(special_w) applyFuncParallel(solver,vec_propre,solver->weight);
      else applyFuncParallel(solver,uniforme,solver->weight);
      break;
    case ARRET_JCM_RELATIF:
      assert(argc > 5);
      //sscanf(argv[4],"%lf",& solver->tol_rel);
      assert(solver->tol_rel > 0);
      //sscanf(argv[5],"%i",& solver->slide);
      assert(solver->slide >= 1);
      //solver->tol_abs = 0.0;
      //special_w = 0;
      applyFuncParallel(solver,uniforme,solver->weight);
      break;
    case ARRET_JCM_MIXTE:
      assert(argc > 6);
      //sscanf(argv[4],"%lf",& solver->tol_rel);
      assert(solver->tol_rel > 0);
      //sscanf(argv[5],"%lf",& solver->tol_abs);
      assert(solver->tol_abs > 0);
      //sscanf(argv[6],"%i",& solver->slide);
      assert(solver->slide >= 1);
      special_w = 0;
      // if(argc > 7) {
      //   sscanf(argv[7],"%i",& special_w);
      // }
      if(special_w) applyFuncParallel(solver,vec_propre,solver->weight);
      else applyFuncParallel(solver,uniforme,solver->weight);
      break;
    }

    loc_dim[0] = solver->nx;
    loc_dim[1] = solver->ny;
    loc_dim[2] = solver->nz;

    //printf("mk_cluster ; cluster %i ; size = %i ; rank = %i\n",cluster_num,
        //solver->ncpu,solver->rank);

    U_n = calloc(solver->nnn_par,sizeof(double));
    assert(U_n != NULL);
    F_n = calloc(solver->nnn_par,sizeof(double));
    assert(F_n != NULL);
    A = calloc(N_MAT*solver->nnn_par,sizeof(double));
    assert(A != NULL);

    tmp1 = calloc(solver->nnn_par,sizeof(double));
    assert(tmp1 != NULL);
    tmp2 = calloc(solver->nnn_par,sizeof(double));
    assert(tmp2 != NULL);
    tmp3 = calloc(solver->nnn_par,sizeof(double));
    assert(tmp3 != NULL);
    tmp4 = calloc(solver->nnn_par,sizeof(double));
    assert(tmp4 != NULL);

    applyFuncParallel(solver,zero,U_n);
    if(init_prefix[0]) assert(solverLoad(solver,U_n,init_prefix) == 0);
    applyFuncParallel(solver,lapla_sol0,F_n);
    convec = 0.0/*DIFF_NU-CONV_R*/;
    writeMatrix(dim,loc_dim,DIFF_NU,convec,convec,convec,tmp1,tmp2,tmp3,
        /* alpha = */ 1.0,/* lambda = */ 1.0,CL_DIRIC,A);

    tic = MPI_Wtime();
    iter = solverSolve(solver,A,U_n,F_n,n_max,1e-6,
        tmp1,tmp2,tmp3,tmp4);
    toc = MPI_Wtime();
    if(dump_prefix[0]) solverDump(solver,U_n,dump_prefix);

    makeReport(solver,message);
    if(masters != MPI_COMM_NULL) {
      int master_rk, master_ncpu, i;
      int *all_relax, all_total;

      ierr = MPI_Comm_rank(masters,& master_rk);
      ierr = MPI_Comm_size(masters,& master_ncpu);
      assert(ncluster == master_ncpu);

      all_relax = NULL;
      if(master_rk == 0) {
        all_relax = calloc(ncluster,sizeof(int));
      }

      MPI_Gather(& solver->total_relax,1,MPI_INT,all_relax,1,MPI_INT,0,masters);

      if(master_rk == 0) {
        all_total = 0;
        for(i=0; i<ncluster; i++) {
    printf("** %i relaxations on cluster %i\n",all_relax[i],i);
    all_total += all_relax[i];
        }
        printf("*** total relaxation on all clusters = %i\n",all_total);
        free(all_relax);

        printf("*** elapsed time = %f\n",toc-tic);
        switch(solver->type_test) {
        case ARRET_STD:
          printf("*** test arret standard (erreur absolue)\n");
          printf("** seuil tolerance : %e\n",solver->tol_abs);
          printf("** sliding iteration : %i\n",solver->slide);
          break;
        case ARRET_JCM_ABSOLU:
          printf("*** test arret JCM erreur absolue\n");
          printf("** seuil tolerance : %e\n",solver->tol_abs);
          printf("** sliding iteration : %i\n",solver->slide);
          break;
        case ARRET_JCM_RELATIF:
          printf("*** test arret JCM erreur relative\n");
          printf("** seuil tolerance : %e\n",solver->tol_rel);
          printf("** sliding iteration : %i\n",solver->slide);
          break;
        case ARRET_JCM_MIXTE:
          printf("*** test arret JCM mixte\n");
          printf("** seuil tolerance relatif : %e\n",solver->tol_rel);
          printf("** seuil tolerance absolu : %e\n",solver->tol_abs);
          printf("** sliding iteration : %i\n",solver->slide);
          break;
        }
        if(special_w) printf("** ponderation vecteur propre\n");
        else printf("** ponderation uniforme\n");
      }
    }

    free(tmp4);
    free(tmp3);
    free(tmp2);
    free(tmp1);

    free(A);
    free(F_n);
    free(U_n);

    ierr = solverReset(solver);
    assert(ierr == 0);

    MPI_Finalize();

    return(0);
  }

