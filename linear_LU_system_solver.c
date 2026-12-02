#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "fdecl.h"

/****************************************************************/
/* Two procedures for Gaussian elimination and forward/backward */
/* subtitution.							*/
/*      - fullPiv   LU-decomposition using full pivoting.	*/
/*      - fullBsv   Forward and backward substitution for the	*/
/*                  factored form produced by fullPiv.		*/
/****************************************************************/

#define max(A,B) ((A)>(B) ? (A) : (B) )
#define min(A,B) ((A)<(B) ? (A) : (B) )
#define sign(A) ( (A)>0?1:((A)<0?-1:0) )

int fullPiv(double **a, int na, int row[], int col[], double eps)
 {
  int i,k,j,kp,jp,ci;
  double piv,pivMax,pt,m,*pk,*pi,*pkj;
  pivMax = 0.0;
  /* Set up row, col permutation matrices */
  for(i=0; i<na; i++) row[i] = col[i] = i;
  /* Loop through rows */
  for(i=0; i<na; i++) {
   /* Search for next pivot element */
   piv = -1.0;
   for( k=i; k<na; k++) {
    pk = a[row[k]];
    for( j=i; j<na; j++) {
     if ( (pt=fabs(*(pk+col[j]))) > piv ) {
      kp=k; jp=j; piv=pt;
     }
    }
   }
   /* Check for nearly singular matrix */
   pivMax = max(piv,pivMax);
   if (piv == 0.0 || piv < eps * pivMax)
    return(i+1);
   /* Perform interchange */
   if (i!=kp) { k=row[kp]; row[kp]=row[i]; row[i]=k; }
   if (i!=jp) { k=col[jp]; col[jp]=col[i]; col[i]=k; }
   /* Eliminate */
   ci=col[i]; pi=a[row[i]];
   for(k = i+1; k<na; k++) {
    pk = a[row[k]];
    pkj = pk+ci;
    m = *pkj = (*pkj)/(*(pi+ci)); /* The multiplier for row k */
    for(j = i+1; j<na; j++) {
     pkj=pk+col[j];
     *pkj = *pkj - m * ( *(pi+col[j]) );
    }
   }
  }
  return(0); /* Successful completion */
 }

void fullBsv(double **a, int na, int row[], int col[], double x[], double z[], 
                                            double b[], int mode)
 {
 /* mode = 0  PLz = b		  */
 /*      = 1  PLz = b and UQx = z */
 /*      = 2              UQx = z */
 /*********************************/
  int i,j,na1;
  double *pi,*pj,*ai;
  /* Forward solve */
  if (mode<2) {
   for(i=0,pi=z; i<na; i++,pi++) {
    *pi=b[row[i]]; ai=a[row[i]];
    for(j=0,pj=z; j<i; j++,pj++)
     *pi -= (*pj)*(*(ai+col[j]));
   }
  }
  /* Backward solve */
  if (mode>0) {
   na1=na-1;
   for(i=na1; i>=0; i--) {
    pi=x+col[i]; ai=a[row[i]];
    *pi=z[i];
    for(j=na1; j>i; j--) {
     *pi -= (*(ai+col[j])) * x[col[j]];
    }
    *pi = *pi/(*(ai+col[i]));
   }
  }
 }

int inverse(double *a[], double *b[], double *scr[], int row[], int col[],
             int na, double eps)
 {
  double t;
  int j,k;

  /* Factor matrix a */
  if ( (j = fullPiv(a,na,row,col,eps)) > 0 )
   return(j);

  /* Backsolve for inverse */
  for(j=0; j<na; j++) {
   for(k=0; k<na; k++) {
    if (k == j)
     *(scr[0]+k) = 1.0;
    else
     *(scr[0]+k) = 0.0;
   }
   
   fullBsv(a,na,row,col,b[j],scr[1],scr[0], (int) 1 );
  }

  /* Transpose inverse to standard row-col form. */
  for(j=0; j<na; j++)
   for(k=j+1; k<na; k++) {
    t = *(b[j]+k);
    *(b[j]+k) = *(b[k]+j);
    *(b[k]+j) = t;
   }

  return(0);

 } /* End of inverse */

double **dmatrix(int nrl, int nrh, int ncl, int nch)
{
	int i;
	double **m;

	m=(double **) malloc((unsigned) (nrh-nrl)*sizeof(double*));
	if (!m){
	  printf("allocation failure 1 in dmatrix()\n");
	}
	m -= nrl;

	for(i=nrl;i<nrh;i++) {
		m[i]=(double *) malloc((unsigned) (nch-ncl)*sizeof(double));
		if (!m[i]){
		  printf("allocation failure 2 in dmatrix()\n");
		}
		m[i] -= ncl;
	}
	return m;
}

double *dvector(int nl, int nh)
{
	double *v;

	v=(double *)malloc((unsigned) (nh-nl)*sizeof(double));
	if (!v) {
	  printf("allocation failure in dvector()\n");
	}
	return v-nl;
}
