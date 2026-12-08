/*
   - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
   SLEPc - Scalable Library for Eigenvalue Problem Computations
   Copyright (c) 2002-, Universitat Politecnica de Valencia, Spain

   This file is part of SLEPc.
   SLEPc is distributed under a 2-clause BSD license (see LICENSE).
   - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
*/

static char help[] = "Solves the 2-D Laplacian eigenproblem on successively finer grids with grid sequencing.\n\n"
"The command line options are:\n"
"  -generalized, to solve the generalized problem with a lumped mass matrix.\n"
"  -da_grid_x nx -da_grid_y ny, to set the size of the coarsest grid.\n"
"  -eps_grid_sequence steps, to set the number of grid refinements.\n\n";

#include <slepceps.h>
#include <petscdmda.h>

/*
   Creates the finite difference discretization of the Laplacian with homogeneous
   Dirichlet boundary conditions on the unit square, for the grid of the EPS DM.
   The default grid has different spacings in x and y, so all eigenvalues are simple.
   The generalized problem uses the lumped mass matrix of bilinear finite elements.
*/
static PetscErrorCode CreateOperators(EPS eps,Mat *A,Mat *B,PetscCtx ctx)
{
  DM          da;
  MatStencil  row,col[5];
  PetscScalar v[5],sx,sy,s=1.0;
  PetscReal   hx,hy;
  PetscInt    i,j,k,M,N,xs,ys,xm,ym;
  PetscBool   generalized = *(PetscBool*)ctx;

  PetscFunctionBeginUser;
  PetscCall(EPSGetDM(eps,&da));
  PetscCall(DMDAGetInfo(da,NULL,&M,&N,NULL,NULL,NULL,NULL,NULL,NULL,NULL,NULL,NULL,NULL));
  PetscCall(DMDAGetCorners(da,&xs,&ys,NULL,&xm,&ym,NULL));
  hx = 1.0/(M+1);
  hy = 1.0/(N+1);
  if (generalized) s = hx*hy;
  sx = s/(hx*hx);
  sy = s/(hy*hy);
  PetscCall(DMCreateMatrix(da,A));
  if (generalized) PetscCall(DMCreateMatrix(da,B));
  for (j=ys;j<ys+ym;j++) {
    for (i=xs;i<xs+xm;i++) {
      row.i = i; row.j = j;
      k = 0;
      col[k].i = i; col[k].j = j; v[k++] = 2.0*(sx+sy);
      if (i>0)   { col[k].i = i-1; col[k].j = j;   v[k++] = -sx; }
      if (i<M-1) { col[k].i = i+1; col[k].j = j;   v[k++] = -sx; }
      if (j>0)   { col[k].i = i;   col[k].j = j-1; v[k++] = -sy; }
      if (j<N-1) { col[k].i = i;   col[k].j = j+1; v[k++] = -sy; }
      PetscCall(MatSetValuesStencil(*A,1,&row,k,col,v,INSERT_VALUES));
      if (generalized) PetscCall(MatSetValuesStencil(*B,1,&row,1,&row,&s,INSERT_VALUES));
    }
  }
  PetscCall(MatAssemblyBegin(*A,MAT_FINAL_ASSEMBLY));
  if (generalized) PetscCall(MatAssemblyBegin(*B,MAT_FINAL_ASSEMBLY));
  PetscCall(MatAssemblyEnd(*A,MAT_FINAL_ASSEMBLY));
  if (generalized) PetscCall(MatAssemblyEnd(*B,MAT_FINAL_ASSEMBLY));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* Computes the smallest eigenvalues of the discrete Laplacian on an M x N grid */
static PetscErrorCode GetExactEigenvalues(PetscInt M,PetscInt N,PetscInt nev,PetscReal *exact)
{
  PetscReal hx = 1.0/(M+1),hy = 1.0/(N+1),sx,sy,*evals;
  PetscInt  i,j,n = PetscMin(M,nev),m = PetscMin(N,nev),l = 0;

  PetscFunctionBeginUser;
  PetscCall(PetscMalloc1(n*m,&evals));
  for (i=1;i<=n;i++) {
    sx = PetscSinReal(0.5*PETSC_PI*i*hx)/hx;
    for (j=1;j<=m;j++) {
      sy = PetscSinReal(0.5*PETSC_PI*j*hy)/hy;
      evals[l++] = 4.0*(sx*sx+sy*sy);
    }
  }
  PetscCall(PetscSortReal(l,evals));
  for (i=0;i<nev;i++) exact[i] = evals[i];
  PetscCall(PetscFree(evals));
  PetscFunctionReturn(PETSC_SUCCESS);
}

int main(int argc,char **argv)
{
  EPS         eps;
  DM          da;
  PetscScalar kr;
  PetscReal   tol,error,maxerr = 0.0,*exact;
  PetscInt    i,M,N,nev,nconv,steps;
  PetscBool   generalized = PETSC_FALSE;

  PetscFunctionBeginUser;
  PetscCall(SlepcInitialize(&argc,&argv,NULL,help));
  PetscCall(PetscOptionsGetBool(NULL,NULL,"-generalized",&generalized,NULL));

  PetscCall(DMDACreate2d(PETSC_COMM_WORLD,DM_BOUNDARY_NONE,DM_BOUNDARY_NONE,DMDA_STENCIL_STAR,7,5,PETSC_DECIDE,PETSC_DECIDE,1,1,NULL,NULL,&da));
  PetscCall(DMSetFromOptions(da));
  PetscCall(DMSetUp(da));

  /* The operators are created by the callback on each grid */
  PetscCall(EPSCreate(PETSC_COMM_WORLD,&eps));
  PetscCall(EPSSetDM(eps,da));
  PetscCall(DMDestroy(&da));
  PetscCall(EPSSetCreateOperators(eps,CreateOperators,&generalized));
  PetscCall(EPSSetProblemType(eps,generalized? EPS_GHEP: EPS_HEP));
  PetscCall(EPSSetWhichEigenpairs(eps,EPS_SMALLEST_REAL));
  PetscCall(EPSSetGridSequence(eps,2));
  PetscCall(EPSSetFromOptions(eps));
  PetscCall(EPSSolve(eps));

  /* Compare with the exact eigenvalues on the finest grid */
  PetscCall(EPSGetGridSequence(eps,&steps));
  PetscCall(EPSGetDM(eps,&da));
  PetscCall(DMDAGetInfo(da,NULL,&M,&N,NULL,NULL,NULL,NULL,NULL,NULL,NULL,NULL,NULL,NULL));
  PetscCall(PetscPrintf(PETSC_COMM_WORLD," Grid sequence with %" PetscInt_FMT " refinements, finest grid %" PetscInt_FMT " x %" PetscInt_FMT "\n",steps,M,N));
  PetscCall(EPSGetDimensions(eps,&nev,NULL,NULL));
  PetscCall(EPSGetConverged(eps,&nconv));
  PetscCheck(nconv>=nev,PETSC_COMM_WORLD,PETSC_ERR_NOT_CONVERGED,"Only %" PetscInt_FMT " of %" PetscInt_FMT " eigenvalues converged",nconv,nev);
  PetscCall(EPSGetTolerances(eps,&tol,NULL));
  PetscCall(PetscMalloc1(nev,&exact));
  PetscCall(GetExactEigenvalues(M,N,nev,exact));
  for (i=0;i<nev;i++) {
    PetscCall(EPSGetEigenvalue(eps,i,&kr,NULL));
    error = PetscAbsScalar(kr-exact[i])/exact[i];
    maxerr = PetscMax(maxerr,error);
    PetscCall(PetscPrintf(PETSC_COMM_WORLD,"   %.5f\n",(double)PetscRealPart(kr)));
  }
  if (maxerr<100*tol) PetscCall(PetscPrintf(PETSC_COMM_WORLD," Eigenvalues agree with the exact values\n"));
  else PetscCall(PetscPrintf(PETSC_COMM_WORLD," Maximum relative error %g\n",(double)maxerr));

  PetscCall(PetscFree(exact));
  PetscCall(EPSDestroy(&eps));
  PetscCall(SlepcFinalize());
  return 0;
}

/*TEST

   testset:
      args: -eps_nev 4 -eps_converged_reason
      requires: !single
      filter: sed -e "s/ (.*$//"
      output_file: output/ex61_1.out
      test:
         suffix: 1
      test:
         suffix: 1_generalized
         args: -generalized
      test:
         suffix: 1_parallel
         nsize: 2
      test:
         suffix: 1_lobpcg
         args: -eps_type lobpcg

   test:
      suffix: 2
      args: -eps_nev 4 -eps_grid_sequence 1 -eps_view
      requires: !single
      filter: grep -i "grid sequence"

TEST*/
