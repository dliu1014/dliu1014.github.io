#include <math.h>
#include "display.h"
#include "misc.h"

void zeroize_force(hybroid *h)
{
  int i;
  vector *f;

  for (i = 0; i < h->numnodes; i++) {
    f = &h->nodes[i].force;
    vzeroize(*f); 
  }
}


void unrotate_force(hybroid *h)
{
  int i;
  node *ndei, *nds = h->nodes;
  vector *f, *rf;
  quaternion inverse_q;
  double inverse_rotation_matrix[3][3];
  
  inverse_q.w =  - (h->orientation.w);
  vset(h->orientation.v, inverse_q.v);
  unit_quaternion_to_rotation_matrix(inverse_q, inverse_rotation_matrix);

  for (i = 0; i < h->numnodes; i++) {
    ndei = &nds[i];
    f = &ndei->force;
    rf = &ndei->rforce;
    matvecmult(inverse_rotation_matrix, *f, *rf);
  }
}

void compute_net_applied_force_and_torque(hybroid *h)
{
  int i;
  node *nde;
  vector *p, *f, r, temp, *t = &h->translation;
  vector *nf = &h->net_applied_force, *nt = &h->net_applied_torque;

  vzeroize(*nf); vzeroize(*nt);

  for (i = 0; i < h->numnodes; i++) {
      nde = &h->nodes[i];
      p = &nde->posit;
      vminus(*p, *t, r);

      f = &nde->force;
      vinc(*f, *nf);

      vcross(r, *f, temp);
      vinc(temp, *nt);      
  }
}


void compute_net_damping_force_and_torque(hybroid *h)
{
  int i;
  node *nde;
  vector *p, *v, df, r, temp, *t = &h->translation;
  vector *nf = &h->net_damping_force, *nt = &h->net_damping_torque;
  double d = h->damp;

  vzeroize(*nf); vzeroize(*nt);

  for (i = 0; i < h->numnodes; i++) {
      nde = &h->nodes[i];
      p = &nde->posit;
      vminus(*p, *t, r);

      v = &nde->veloc;
      vscale(d, *v, df);
      
      vinc(df, *nf);

      vcross(r, df, temp);
      vinc(temp, *nt);      
  }
}

static void patch_nodes(const hybroid *h, int row, int col, node *corners[4])
{
  int next = (col + 1) % h->vsize;
  node *south = &h->nodes[h->numnodes - 2];
  node *north = &h->nodes[h->numnodes - 1];
  corners[0] = row < 0 ? south : &h->nodes[row * h->vsize + col];
  corners[1] = row < 0 ? south : &h->nodes[row * h->vsize + next];
  corners[2] = row + 1 == h->usize ? north : &h->nodes[(row + 1) * h->vsize + col];
  corners[3] = row + 1 == h->usize ? north : &h->nodes[(row + 1) * h->vsize + next];
}

void nodes_in_patch(hybroid *h, double u, double v,
                    node **n00, node **n01, node **n10, node **n11)
{
  if (!isfinite(u))
    u = h->ubegin;
  if (!isfinite(v))
    v = h->vbegin;
  double fraction = (u - h->ubegin) / h->ustep;
  int row = (int)floor(Limit(fraction, -1.0, h->usize - 1.0));
  double longitude = fmod((v - h->vbegin) / h->vstep, h->vsize);
  if (longitude < 0.0)
    longitude += h->vsize;
  int col = (int)floor(longitude) % h->vsize;
  node *corners[4];
  patch_nodes(h, row, col, corners);
  *n00 = corners[0];
  *n01 = corners[1];
  *n10 = corners[2];
  *n11 = corners[3];
}

void distribute_force_on_nodes
  (vector *force, double s, double t, double h, double k,
   node *n00, node *n01, node *n10, node *n11)
{
  double hk = h * k;
  vector f;
  
  vscale1((h - s) * (k - t) / hk, *force, f);
  vinc(f, n00->force);

  vscale1(s * (k - t) / hk, *force, f);
  vinc(f, n10->force);

  vscale1(s * t / hk, *force, f);
  vinc(f, n11->force);

  vscale1((h - s) * t / hk, *force, f);
  vinc(f, n01->force);
}



typedef struct patch_attachment {
  node *corners[4];
  double s, t;
  int row, col;
} patch_attachment;

static double outside_interval(double value, double a, double b, double c, double d)
{
  return fmax(0.0, fmax(fmin(fmin(a, b), fmin(c, d)) - value,
                        value - fmax(fmax(a, b), fmax(c, d))));
}

static double nearest_patch(const hybroid *h, vector p, patch_attachment *result)
{
  double best = INFINITY;
  for (int row = -1; row < h->usize; row++) {
    for (int col = 0; col < h->vsize; col++) {
      patch_attachment current = { .s = 0.5, .t = 0.5, .row = row, .col = col };
      patch_nodes(h, row, col, current.corners);
      vector *a = &current.corners[0]->posit, *b = &current.corners[1]->posit;
      vector *c = &current.corners[2]->posit, *d = &current.corners[3]->posit;

      /* The patch lies inside the bounding box of its four corners. */
      double x = outside_interval(p.x, a->x, b->x, c->x, d->x);
      double y = outside_interval(p.y, a->y, b->y, c->y, d->y);
      double z = outside_interval(p.z, a->z, b->z, c->z, d->z);
      if (x*x + y*y + z*z >= best)
        continue;

      int iterations;
      double squared;
      compute_nearest_point_on_bilinear_patch(&p, &current.s, &current.t, 1.0, 1.0,
                                              a, b, c, d, 1.0e-8, &iterations, &squared);
      if (squared < best) {
        best = squared;
        *result = current;
      }
    }
  }
  return best;
}

double distance_to_mesh_surface(const hybroid *h, vector point)
{
  patch_attachment patch;
  return sqrt(nearest_patch(h, point, &patch));
}

void compute_range_data_forces(hybroid *h)
{
  for (int i = 0; i < h->numdatapoints; i++) {
    range_datapoint *point = &h->range_data[i];
    patch_attachment patch;
    if (!isfinite(nearest_patch(h, point->position, &patch)))
      continue;

    node **n = patch.corners;
    vector surface, force;
    bilinear_patch(patch.s, patch.t, 1.0, 1.0,
                   &n[0]->posit, &n[1]->posit, &n[2]->posit, &n[3]->posit, &surface);
    vminus(point->position, surface, force);
    vscale(point->strength_force, force, force);
    distribute_force_on_nodes(&force, patch.s, patch.t, 1.0, 1.0,
                              n[0], n[1], n[2], n[3]);
    point->u = h->ubegin + (patch.row + patch.s) * h->ustep;
    point->v = h->vbegin + (patch.col + patch.t) * h->vstep;
  }
}

void compute_range_data_forces_exhaustive(hybroid *h)
{
  for (int i = 0; i < h->numdatapoints; i++) {
    range_datapoint *point = &h->range_data[i];
    vector separation;
    double distance;
    node *nearest = nearest_hybroid_node(h, &point->position, &separation,
                                         &distance);
    point->nearest_node = nearest;
    if (nearest) {
      vscale(point->strength_force, separation, separation);
      vinc(separation, nearest->force);
    }
  }
}


hybroid *nearest_hybroid(hybroid **hybroids, int num_hybroids, vector *point,
                         vector *separation, double *distance)
{
  hybroid *nearest = NULL;
  double best = INFINITY;
  vzeroize(*separation);
  for (int i = 0; i < num_hybroids; i++) {
    vector delta;
    vminus(*point, hybroids[i]->translation, delta);
    double squared = vdot(delta, delta);
    if (squared < best) {
      best = squared;
      *separation = delta;
      nearest = hybroids[i];
    }
  }
  *distance = sqrt(best);
  return nearest;
}


node *nearest_hybroid_node(const hybroid *h, const vector *point,
                           vector *separation, double *distance)
{
  node *nearest = NULL;
  double best = INFINITY;
  vzeroize(*separation);
  for (int i = 0; i < h->numnodes; i++) {
    vector delta;
    vminus(*point, h->nodes[i].posit, delta);
    double squared = vdot(delta, delta);
    if (squared < best) {
      best = squared;
      *separation = delta;
      nearest = &h->nodes[i];
    }
  }
  *distance = sqrt(best);
  return nearest;
}


void bat_spring_force(vector *bat_position, hybroid *h, double strength)
{
  node *bat_node;
  double d;
  vector separation;
  
  bat_node = nearest_hybroid_node(h, bat_position, &separation, &d);
  if (!bat_node)
    return;
  vscale(strength, separation, separation);
  vinc(separation, bat_node->force);
  display_bat_spring(bat_position, &bat_node->posit);
}


void tabletop_forces
  (hybroid *h, double tabletop_z_position, double strength)
{
  int i;
  node *nde, *nds = h->nodes;
  double d;

  for (i = 0; i < h->numnodes; i++) {
    nde = &nds[i];
    d = nde->posit.z - tabletop_z_position;
    if (d < 0.0) nde->force.z -= strength * d;
  }
}


void limit_external_forces
  (hybroid *h, double force_mag_limit)
{
  int i;
  node *nds = h->nodes;
  vector *f;
  double m, force_mag_limit_sq = force_mag_limit * force_mag_limit;

  for (i = 0; i < h->numnodes; i++) {
    f = &nds[i].force;
    m = f->x * f->x + f->y * f->y + f->z * f->z;
    if (m > force_mag_limit_sq) { 
      vscale(force_mag_limit / sqrt(m), *f, *f);
    }
  }
}


static double image_sample(const int *image, int width, int height,
                           double x, double y, double *dx, double *dy)
{
  *dx = *dy = 0.0;
  if (!image || width < 2 || height < 2 ||
      !(x >= 0.0 && x <= width - 1 && y >= 0.0 && y <= height - 1))
    return 0.0;

  int ix = (int)fmin(x, width - 2), iy = (int)fmin(y, height - 2);
  double u = x - ix, v = y - iy;
  const int *left = image + (size_t)ix * height + iy;
  const int *right = left + height;
  double bottom_slope = (double)right[0] - left[0];
  double top_slope = (double)right[1] - left[1];
  double below = left[0] + u * bottom_slope;
  double above = left[1] + u * top_slope;
  *dx = (1.0 - v) * bottom_slope + v * top_slope;
  *dy = above - below;
  return below + v * (above - below);
}

void image_interp_grad(double x, double y, const int *image, int width, int height,
                       double *dx, double *dy)
{
  image_sample(image, width, height, x, y, dx, dy);
}

double image_pixels_per_unit(const hybroid *h)
{
  return (fmax(h->image_xsize, h->image_ysize) - 1.0) / 3.6;
}

void compute_image_forces(hybroid *h, double z_threshold)
{
  double scale = image_pixels_per_unit(h);
  double x_origin = (h->image_xsize - 1) / 2.0;
  double y_origin = (h->image_ysize - 1) / 2.0;
  double strength = h->strength_image_force * scale / 255.0;
  for (int i = 0; i < h->numnodes; i++) {
    node *n = &h->nodes[i];
    if (fabs(n->posit.z) < z_threshold) {
      double dx, dy;
      image_interp_grad(n->posit.x * scale + x_origin, n->posit.y * scale + y_origin,
                        h->image, h->image_xsize, h->image_ysize, &dx, &dy);
      n->force.x += strength * dx;
      n->force.y += strength * dy;
    }
  }
}

double image_potential(const hybroid *h, double z_threshold)
{
  double scale = image_pixels_per_unit(h);
  double x_origin = (h->image_xsize - 1) / 2.0;
  double y_origin = (h->image_ysize - 1) / 2.0;
  double sum = 0.0;
  for (int i = 0; i < h->numnodes; i++) {
    vector p = h->nodes[i].posit;
    if (fabs(p.z) < z_threshold) {
      double dx, dy;
      sum += image_sample(h->image, h->image_xsize, h->image_ysize,
                          p.x * scale + x_origin, p.y * scale + y_origin, &dx, &dy);
    }
  }
  return (sum / 255.0) / h->numnodes;
}

void projected_spring_force(const vector *target, node *n, vector unit_normal,
                            double strength)
{
  vector separation, normal;
  vminus(*target, n->posit, separation);
  double along_normal = vdot(separation, unit_normal);
  vscale(along_normal, unit_normal, normal);
  vdec(normal, separation);
  vscale(strength, separation, separation);
  vinc(separation, n->force);
}

void mouse_spring_force(vector *target, node *n, double strength)
{
  projected_spring_force(target, n, (vector){0.0, 0.0, 1.0}, strength);
}
