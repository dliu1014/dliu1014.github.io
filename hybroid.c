#include <errno.h>
#include <limits.h>
#include <string.h>
#include <stdlib.h>

#include "fdecl.h"

static int allocate_hybroid(hybroid *h)
{
  h->numnodes = h->usize * h->vsize + 2;
  h->numelems = 2 * h->usize * h->vsize;
  h->nodes = calloc((size_t)h->numnodes, sizeof(*h->nodes));
  h->elems = calloc((size_t)h->numelems, sizeof(*h->elems));
  if (!h->nodes || !h->elems)
    return 0;

  for (int i = 0; i < h->numnodes; i++) {
    node *n = &h->nodes[i];
    int pole = i >= h->numnodes - 2;
    size_t slots = pole ? h->vsize : 6;
    n->elements = calloc(slots, sizeof(*n->elements));
    n->corr_number = calloc(slots, sizeof(*n->corr_number));
    if (!n->elements || !n->corr_number)
      return 0;

    if (pole) {
      n->many_neighbors = calloc(slots, sizeof(*n->many_neighbors));
      if (!n->many_neighbors)
        return 0;
    } else {
      for (size_t slot = 0; slot < slots; slot++)
        n->corr_number[slot] = -1;
    }
  }
  return 1;
}

void free_hybroid(hybroid *h)
{
  if (!h)
    return;
  if (h->nodes) {
    for (int i = 0; i < h->numnodes; i++) {
      free(h->nodes[i].many_neighbors);
      free(h->nodes[i].elements);
      free(h->nodes[i].corr_number);
    }
  }
  free(h->range_data);
  free(h->nodes);
  free(h->elems);
  free(h);
}

static int read_mesh_size(FILE *input, hybroid *h)
{
  char u[32], v[32], *end;
  if (fscanf(input, " %*[^\n]%31s %31s", u, v) != 2 ||
      strlen(u) == sizeof(u) - 1 || strlen(v) == sizeof(v) - 1)
    return 0;

  errno = 0;
  long usize = strtol(u, &end, 10);
  if (errno || *end || usize < 1)
    return 0;
  long vsize = strtol(v, &end, 10);
  if (errno || *end || vsize < 3 || usize > INT_MAX / 2 / vsize)
    return 0;

  h->usize = (int)usize;
  h->vsize = (int)vsize;
  return 1;
}

hybroid *make_hybroid(FILE *infile)
{
  const double pi = 3.14159265358979323;
  hybroid *h = calloc(1, sizeof(*h));
  if (!h)
    return NULL;

  /* Each group in the legacy model file starts with a descriptive line. */
  if (!read_mesh_size(infile, h) ||
      fscanf(infile, " %*[^\n]%lf %lf", &h->w0, &h->w1) != 2 ||
      fscanf(infile, " %*[^\n]%lf %lf %lf %lf %lf %lf",
             &h->sc, &h->a1, &h->a2, &h->a3, &h->e1, &h->e2) != 6 ||
      fscanf(infile, " %*[^\n]%lf %lf %lf %lf %lf",
             &h->tapx, &h->tapy, &h->bend1, &h->bend2, &h->bend3) != 5 ||
      fscanf(infile, " %*[^\n]%lf", &h->dt) != 1 ||
      !(h->sc > 0.0) || !(h->a3 > 0.0) ||
      !(h->sc * h->a3 > 0.0) || !isfinite(h->sc * h->a3) ||
      !isfinite(h->w0) || !isfinite(h->w1) ||
      !isfinite(h->sc * h->a1) || !isfinite(h->sc * h->a2) ||
      !isfinite(h->e1) || h->e1 < 0.0 || !isfinite(h->e2) || h->e2 < 0.0 ||
      !isfinite(h->tapx) || !isfinite(h->tapy) ||
      !isfinite(h->bend1) || !isfinite(h->bend2) || !isfinite(h->bend3) ||
      !isfinite(h->dt) || h->dt < 0.0 ||
      !allocate_hybroid(h)) {
    free_hybroid(h);
    return NULL;
  }

  h->ustep = pi / (h->usize + 1);
  h->vstep = 2.0 * pi / h->vsize;
  h->ubegin = -pi / 2.0 + h->ustep;
  h->uend = pi / 2.0 - h->ustep;
  h->vbegin = -pi;
  h->vend = pi - h->vstep;
  h->orientation.w = 1.0;
  unit_quaternion_to_rotation_matrix(h->orientation, h->rotation);
  return h;
}

void init_rect_uv_coords(hybroid *h)
{
  int i, j;
  double u, v, pi = 3.14159265358979323; /* fix me */
  node *p, *nds = h->nodes;

  p = nds;
  for (u = h->ubegin, i = 0; i < h->usize ; u += h->ustep, i++)
    for (v = h->vbegin, j = 0; j < h->vsize; v += h->vstep, j++) {
      p->uu = u; p->vv = v;
      p++;
    }
  p->uu = -pi/2.0; p->vv = 0.0;	/* south pole */
  p++;
  p->uu = pi/2.0; p->vv = 0.0;	/* north pole */
  p++;
}


void assemble_hybroid_rectangular_mesh(hybroid *h)
{
  int up, u, un, vp, v, vn, celm = 0;
  int umax = h->usize - 1, vmax = h->vsize - 1, vs = h->vsize;
  int south_pole = h->numnodes - 2, north_pole = h->numnodes - 1;
  node *nds = h->nodes;
  elem *els = h->elems;

  init_rect_uv_coords(h);
 
  /* make torroidal mesh */
  for (up = umax, u = 0, un = umax ? 1 : 0; u <= umax; 
       up = u, u++, un = (u == umax) ? 0 : u+1)
    for (vp = vmax, v = 0, vn = 1; v <= vmax;
	 vp = v, v++, vn = (v == vmax) ? 0 : v+1) {
      nds[u * vs + v].neighbors[0] = &nds[up * vs + v]; /* south */
      nds[u * vs + v].neighbors[1] = &nds[u * vs + vp];	/* west */
      nds[u * vs + v].neighbors[2] = &nds[u * vs + vn];	/* east */
      nds[u * vs + v].neighbors[3] = &nds[un * vs + v];	/* north */
      nds[u * vs + v].num_neighbors = 4;



      /* make all the 4 node elements */
      if (u != umax) {
#if 0
        els[celm].vertices[0] = &nds[u * vs + v]; /* 1st vertex */
        els[celm].vertices[1] = &nds[un * vs + v]; /* 2nd vertex */
        els[celm].vertices[2] = &nds[un * vs + vn]; /* 3rd vertex */
        els[celm].vertices[3] = &nds[u * vs + vn]; /* 4th vertex */
        els[celm].nomnodes = 4;                    /* number of nodes */
        els[celm].elemtype = 0;                   /* element type */
        celm++;
#endif

        els[celm].vertices[0] = &nds[u * vs + v];
        els[celm].vertices[1] = &nds[un * vs + v];
        els[celm].vertices[2] = &nds[u * vs + vn];  
        els[celm].nomnodes = 3;                    /* number of nodes */
        els[celm].elemtype = 2;                   /* element type */

	/* initialization of pointers from nodes to elements */
        nds[u * vs + v].elements[nds[u * vs + v].max_elem_num] = &els[celm];
        nds[u * vs + v].corr_number[nds[u * vs + v].max_elem_num] = 0;
        nds[u * vs + v].max_elem_num++;

        nds[un * vs + v].elements[nds[un * vs + v].max_elem_num] = &els[celm];
        nds[un * vs + v].corr_number[nds[un * vs + v].max_elem_num] = 1;
        nds[un * vs + v].max_elem_num++;

        nds[u * vs + vn].elements[nds[u * vs + vn].max_elem_num] = &els[celm];
        nds[u * vs + vn].corr_number[nds[u * vs + vn].max_elem_num] = 2;
        nds[u * vs + vn].max_elem_num++;

        celm++;

        els[celm].vertices[0] = &nds[un * vs + v];
        els[celm].vertices[1] = &nds[un * vs + vn];
        els[celm].vertices[2] = &nds[u * vs + vn];  
        els[celm].nomnodes = 3;                    /* number of nodes */
        els[celm].elemtype = 3;                   /* element type */

	/* initialization of pointers from nodes to elements */
       nds[un * vs + v].elements[nds[un * vs + v].max_elem_num] = &els[celm];
       nds[un * vs + v].corr_number[nds[un * vs + v].max_elem_num] = 0;
       nds[un * vs + v].max_elem_num++;

       nds[un * vs + vn].elements[nds[un * vs + vn].max_elem_num] = &els[celm];
       nds[un * vs + vn].corr_number[nds[un * vs + vn].max_elem_num] = 1;
       nds[un * vs + vn].max_elem_num++;

       nds[u * vs + vn].elements[nds[u * vs + vn].max_elem_num] = &els[celm];
       nds[u * vs + vn].corr_number[nds[u * vs + vn].max_elem_num] = 2;
       nds[u * vs + vn].max_elem_num++;

	celm++;


      }
    }
  
  
  /* undo torus; make spherical mesh with polar caps */
  for (v = 0, vn = 1; v <= vmax; v++, vn = (v == vmax) ? 0 : v+1) {
    nds[0 * vs + v].neighbors[0] = &nds[south_pole];	/* south */
    nds[south_pole].many_neighbors[v] = &nds[0 * vs + v];
    nds[umax * vs + v].neighbors[3] = &nds[north_pole];	/* north */
    nds[north_pole].many_neighbors[v] = &nds[umax * vs + v];


    /* make all the 3 node elements */
    els[celm].vertices[0] = &nds[south_pole]; /* first vertex */
    els[celm].vertices[1] = &nds[0 * vs + v]; /* second vertex */
    els[celm].vertices[2] = &nds[0 * vs + vn]; /* third vertex */
    els[celm].nomnodes = 3;              /* number of nodes */
    els[celm].elemtype = 1;             /* element type */

    /* initialization of pointers from nodes to elements */
    nds[south_pole].elements[nds[south_pole].max_elem_num] = &els[celm];
    nds[south_pole].corr_number[nds[south_pole].max_elem_num] = 0;
    nds[south_pole].max_elem_num++;
    
    nds[0 * vs + v].elements[nds[0 * vs + v].max_elem_num] = &els[celm];
    nds[0 * vs + v].corr_number[nds[0 * vs + v].max_elem_num] = 1;
    nds[0 * vs + v].max_elem_num++;
    
    nds[0 * vs + vn].elements[nds[0 * vs + vn].max_elem_num] = &els[celm];
    nds[0 * vs + vn].corr_number[nds[0 * vs + vn].max_elem_num] = 2;
    nds[0 * vs + vn].max_elem_num++;

    celm++;

    els[celm].vertices[0] = &nds[umax * vs + v]; /* first vertex */
    els[celm].vertices[1] = &nds[north_pole];    /* second vertex */
    els[celm].vertices[2] = &nds[umax * vs + vn]; /* third vertex */
    els[celm].nomnodes = 3;                /* number of nodes */
    els[celm].elemtype = 2;                /* element type */

    /* initialization of pointers from nodes to elements */
    nds[umax * vs + v].elements[nds[umax * vs + v].max_elem_num] = &els[celm];
    nds[umax * vs + v].corr_number[nds[umax * vs + v].max_elem_num] = 0;
    nds[umax * vs + v].max_elem_num++;

    nds[north_pole].elements[nds[north_pole].max_elem_num] = &els[celm];
    nds[north_pole].corr_number[nds[north_pole].max_elem_num] = 1;
    nds[north_pole].max_elem_num++;
    
   nds[umax * vs + vn].elements[nds[umax * vs + vn].max_elem_num] = &els[celm];
   nds[umax * vs + vn].corr_number[nds[umax * vs + vn].max_elem_num] = 2;
   nds[umax * vs + vn].max_elem_num++;


    celm++;
  }
  nds[south_pole].num_neighbors = nds[north_pole].num_neighbors = vs;
}
