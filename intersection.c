#include <math.h>

#include "fdecl.h"
#include "misc.h"

#define ITMAX 200
#define EPS 1.0e-10

void bilinear_patch
  (double s, double t, double h, double k,
   vector *p00, vector *p01, vector *p10, vector *p11,
   vector *f)
{
  double hs = h - s, kt = k - t, hk = h * k;
  vector p00p, p10p, p01p, p11p;

  vscale1(hs * kt / hk, *p00, p00p);
  vscale1(s  * kt / hk, *p10, p10p);
  vscale1(s  *  t / hk, *p11, p11p);
  vscale1(hs *  t / hk, *p01, p01p);
  vplus(p00p, p10p, p00p);
  vplus(p11p, p01p, p11p);
  vplus(p00p, p11p, *f);
}


double squared_distance_to_bilinear_patch
  (vector *p, 
   double s, double t, double h, double k,
   vector *p00, vector *p01, vector *p10, vector *p11)
{
  vector fst;
  bilinear_patch(s, t, h, k, p00, p01, p10, p11, &fst);
  vminus(fst, *p, fst);
  return(fst.x * fst.x + fst.y * fst.y + fst.z * fst.z);
}


void grad_squared_distance_to_bilinear_patch
    (vector *p, 
     double s, double t, double h, double k,
     vector *p00, vector *p01, vector *p10, vector *p11,
     double *fu, double *fv)
{
  double hs = h - s, kt = k - t, hk = h * k;
  vector p00p, p10p, p01p, p11p, fst;

  bilinear_patch(s, t, h, k, p00, p01, p10, p11, &fst);
  vminus(fst, *p, fst);

  vscale1(- kt / hk, *p00, p00p);
  vscale1(  kt / hk, *p10, p10p);
  vscale1(   t / hk, *p11, p11p);
  vscale1(-  t / hk, *p01, p01p);
  vplus(p00p, p10p, p00p);
  vplus(p11p, p01p, p11p);
  vplus(p00p, p11p, p11p);
  *fu = 2.0 * vdot(p11p, fst);

  vscale1(- hs / hk, *p00, p00p);
  vscale1(-  s / hk, *p10, p10p);
  vscale1(   s / hk, *p11, p11p);
  vscale1(  hs / hk, *p01, p01p);
  vplus(p00p, p10p, p00p);
  vplus(p11p, p01p, p11p);
  vplus(p00p, p11p, p11p);
  *fv = 2.0 * vdot(p11p, fst);
}



/* With either parameter fixed the patch is a line segment. */
static double project_fraction(vector offset, vector axis, double previous)
{
  double length_squared = vdot(axis, axis);
  if (length_squared == 0.0)
    return previous;
  double fraction = -vdot(offset, axis) / length_squared;
  return Limit(fraction, 0.0, 1.0);
}

void compute_nearest_point_on_bilinear_patch
  (vector *p, double *u, double *v, double h, double k,
   vector *p00, vector *p01, vector *p10, vector *p11,
   double ftol, int *iter, double *fret)
{
  *iter = 0;
  *fret = INFINITY;
  if (!(h > 0.0) || !(k > 0.0))
    return;

  vector o, a, b, c;
  vminus(*p00, *p, o);
  vminus(*p10, *p00, a);
  vminus(*p01, *p00, b);
  vminus(*p11, *p01, c);
  vdec(a, c);

  double x0 = Limit(*u / h, 0.0, 1.0), y0 = Limit(*v / k, 0.0, 1.0);
  const double starts[] = { y0, 0.0, 0.5, 1.0 };
  const double tolerance = fmax(ftol, 1.0e-12);
  *u = h * x0;
  *v = k * y0;
  *fret = squared_distance_to_bilinear_patch(p, *u, *v, h, k, p00, p01, p10, p11);

  for (size_t seed = 0; seed < sizeof(starts) / sizeof(starts[0]); seed++) {
    double x = x0, y = starts[seed], previous = INFINITY;
    for (int i = 0; i < 32; i++) {
      vector offset, axis;
      vscale(y, b, offset);
      vinc(o, offset);
      vscale(y, c, axis);
      vinc(a, axis);
      x = project_fraction(offset, axis, x);

      vscale(x, a, offset);
      vinc(o, offset);
      vscale(x, c, axis);
      vinc(b, axis);
      y = project_fraction(offset, axis, y);

      vscale(y, axis, axis);
      vinc(axis, offset);
      double distance = vdot(offset, offset);
      if (distance < *fret) {
        *fret = distance;
        *u = h * x;
        *v = k * y;
      }
      (*iter)++;
      if (fabs(previous - distance) <= tolerance * (distance + EPS))
        break;
      previous = distance;
    }
  }
}


void superquadric
  (double u, double v, 
   double r1, double r2, double r3, double e1, double e2,
   vector *f)
{
  double su = sin(u), cu = cos(u); 
  double cv = cos(v), sv = sin(v);

  f->x = r1 * Sign(cu) * pow(fabs(cu), e1) * Sign(cv) * pow(fabs(cv), e2);
  f->y = r2 * Sign(cu) * pow(fabs(cu), e1) * Sign(sv) * pow(fabs(sv), e2);
  f->z = r3 * Sign(su) * pow(fabs(su), e1);
}


double squared_distance_to_superquadric
  (vector *p, double u, double v,
   double r1, double r2, double r3, double e1, double e2)
{
  vector f;
  superquadric(u, v, r1, r2, r3, e1, e2, &f);
  vminus(f, *p, f);
  return(f.x * f.x + f.y * f.y + f.z * f.z);
}


void superquadric_grad_hack
  (double u, double v, 
   double r1, double r2, double r3, double e1, double e2,
   vector *f)
{
  double su = sin(u), cu = cos(u); 
  double cv = cos(v), sv = sin(v);

  f->x = r1 * 
    ((e1 == 0.0) ? 1.0 : (Sign(cu) * pow(fabs(cu), e1))) * 
      ((e2 == 0.0) ? 1.0 : (Sign(cv) * pow(fabs(cv), e2)));
  f->y = r2 *
    ((e1 == 0.0) ? 1.0 : (Sign(cu) * pow(fabs(cu), e1))) * 
      ((e2 == 0.0) ? 1.0 : (Sign(sv) * pow(fabs(sv), e2)));
  f->z = r3 * 
    ((e1 == 0.0) ? 1.0 : (Sign(su) * pow(fabs(su), e1)));
}


void grad_squared_distance_to_superquadric
  (vector *p, 
   double u, double v,
   double r1, double r2, double r3, double e1, double e2,
   double *fu, double *fv)
{
  double su = sin(u), cu = cos(u); 
  double cv = cos(v), sv = sin(v);
  vector f, s;

  superquadric_grad_hack(u, v, r1, r2, r3, e1, e2, &f);
  vminus(f, *p, f);

  superquadric_grad_hack(u, v, r1, r2, r3, (e1 - 1.0), e2, &s);
  s.x *= -e1 * su; s.y *= -e1 * su; s.z *= e1 * cu;
  *fu = 2.0 * vdot(s, f);

  superquadric_grad_hack(u, v, r1, r2, r3, e1, (e2 - 1.0), &s);
  s.x *= -e2 * sv; s.y *= e2 * cv; s.z = 0.0;
  *fv = 2.0 * vdot(s, f);
}


void compute_nearest_point_on_superquadric
  (vector *p, double *u, double *v, double r1, double r2, double r3,
   double e1, double e2, double ftol, int *iter, double *fret)
{
  const double pi = 3.14159265358979323846;
  const double tolerance = fmax(ftol, EPS);
  double step = pi / 4.0;
  *u = Limit(*u, -pi / 2.0, pi / 2.0);
  *v = remainder(*v, 2.0 * pi);
  *fret = squared_distance_to_superquadric(p, *u, *v, r1, r2, r3, e1, e2);

  /* A local angular search also works where the signed-power gradient is singular. */
  for (*iter = 0; *iter < ITMAX && step > tolerance; (*iter)++) {
    double best_u = *u, best_v = *v, best = *fret;
    for (int i = -1; i <= 1; i++) {
      for (int j = -1; j <= 1; j++) {
        if (!i && !j)
          continue;
        double uu = Limit(*u + i * step, -pi / 2.0, pi / 2.0);
        double vv = remainder(*v + j * step, 2.0 * pi);
        double distance = squared_distance_to_superquadric(p, uu, vv, r1, r2, r3, e1, e2);
        if (distance < best) {
          best = distance;
          best_u = uu;
          best_v = vv;
        }
      }
    }
    if (best < *fret) {
      *u = best_u;
      *v = best_v;
      *fret = best;
    } else {
      step *= 0.5;
    }
  }
}


void compute_nearest_point_on_sphere
  (vector *p,
   double *u, double *v,
   double radius,
   double *fret)
{
  double pi = 3.141592653589;
  double x = p->x, y = p->y, z = p->z;
  
  if (x == 0.0 && y == 0.0) {
    *u = (z < 0.0) ? -pi/2.0 : pi/2.0;
    *v = 0.0;
  } else {
    *u = atan2(z, sqrt(x * x + y * y));
    *v = (fabs(y) < 0.000001 && x < 0.0) ? -pi : atan2(p->y, p->x);
  }
  *fret = vlength(*p) - radius;
}

