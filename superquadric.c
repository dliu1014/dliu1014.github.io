#include <math.h>

#include "fdecl.h"
#include "misc.h"


void compute_superquadric(hybroid *h)
{
  double r1 = h->sc * h->a1, r2 = h->sc * h->a2, r3 = h->sc * h->a3;
  double ee1 = h->e1, ee2 = h->e2;
  int i;
  node *nds = h->nodes;

  for (i = 0; i < h->numnodes; i++) 
    compute_superquadric_node(&nds[i], r1, r2, r3, ee1, ee2);

}


void compute_superquadric_node(node *nde, 
			       double r1, double r2, double r3,
			       double e1, double e2)
{
  double cuu = cos(nde->uu), suu = sin(nde->uu);
  double cvv = cos(nde->vv), svv = sin(nde->vv);
  if (fabs(nde->uu) == 3.14159265358979323 / 2.0)
    cuu = 0.0;
  vector *r = &nde->refer;

  double latitude = cuu == 0.0 ? 0.0 : Sign(cuu) * pow(fabs(cuu), e1);
  r->x = r1 * latitude * Sign(cvv) * pow(fabs(cvv), e2);
  r->y = r2 * latitude * Sign(svv) * pow(fabs(svv), e2);
  r->z = r3 * Sign(suu) * pow(fabs(suu), e1);
}


void compute_superquadric_taper_bend(hybroid *h)
{
  double r1 = h->sc * h->a1, r2 = h->sc * h->a2, r3 = h->sc * h->a3;
  double ee1 = h->e1, ee2 = h->e2;
  int i;
  node *nds = h->nodes;

  for (i = 0; i < h->numnodes; i++) 
    compute_superquadric_node_taper_bend(h, &nds[i], r1, r2, r3, ee1, ee2);

}


void compute_superquadric_node_taper_bend(hybroid *h, node *nde, 
			       double r1, double r2, double r3,
			       double e1, double e2)
{
  vector *r = &nde->refer;
  const double pi = 3.14159265358979323;

  compute_superquadric_node(nde, r1, r2, r3, e1, e2);

/* TAPERING */
/* the bigger tapx and tapy are the one end becomes sharper */
/* r3 = sc * a3 */

  r->x = (h->tapx * r->z / r3 + 1) * r->x;
  r->y = (h->tapy * r->z / r3 + 1) * r->y;

/* BENDING */
/* pi * bend3 conrtrols the region that the bending is applied */
/* bend3 should be equal to 1.0, 1.0/2.0, 1.0/3.0 etc */
/* bend1 controls the amount of bending */
/* bend2 defines the location of the bending in the z-direction */
/* Bending is in the x direction, same formula for y direction */
/*
  r->y = r->y + h->bend1 * cos((r->z + h->bend2) / r3 * pi * h->bend3);
*/
  r->x = r->x + h->bend1 * cos((r->z + h->bend2) / r3 * pi * h->bend3);




/* The archive proposed rotating each cross-section after taper and bend. */
  if (h->twist != 0.0) {
    double angle = h->twist * r->z / r3;
    double cosine = cos(angle), sine = sin(angle);
    double x = r->x;
    r->x = x * cosine - r->y * sine;
    r->y = x * sine + r->y * cosine;
  }


/* WRONG BENDING */
/* 0.3 = length in x direction */
/* bending */
/*
  r->x = r->x + 0.8;
  bet = atan(r->y/r->x);
  r11 = cos(alph - bet) * pow(r->x * r->x + r->y * r->y, 1.0/2.0);
  r22 = 1.0/curv - cos(r->z * 1.0/curv) * (1.0/curv - r11);

  r->x = r->x + cos(alph) * (r22 - r11);
  r->y = r->y + sin(alph) * (r22 - r11);
  r->z = sin(r->z * 1.0/curv) * (1.0/curv - r11);
*/
/* END OF WRONG BENDING */
}
