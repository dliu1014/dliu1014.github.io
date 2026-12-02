#include <errno.h>
#include <limits.h>
#include <stdint.h>
#include <string.h>
#include <stdlib.h>

#include "fdecl.h"

static vector noisy_point(vector p, int index)
{
  /* Preserve the original alternating +/- 15 percent perturbation. */
  int increase = index % 2 != 0;
  double factor = increase ? 1.15 : 0.85;
  vector result;
  vscale(factor, p, result);
  if (fabs(result.z) < 0.01)
    result.z = p.z + (increase ? 0.1 : -0.1);
  else if (increase && fabs(result.z + 2.7) < 0.1)
    result.z = p.z - 0.1;
  return result;
}

static void append_point(range_datapoint *points, int *count, vector p,
                         double strength)
{
  points[*count].position = p;
  points[*count].strength_force = strength;
  (*count)++;
}

static range_datapoint *read_xyz_block(FILE *input, int *count, double strength,
                                      enum point_selection selection)
{
  char token[64], *end;
  if (fscanf(input, "%63s", token) != 1 || strlen(token) == sizeof(token) - 1)
    return NULL;
  errno = 0;
  long n = strtol(token, &end, 10);
  if (errno || end == token || *end || n < 0 || n > INT_MAX - 2)
    return NULL;

  /* Sparse readers may add the final samples again. */
  range_datapoint *points = calloc((size_t)n + 2, sizeof(*points));
  if (!points)
    return NULL;

  *count = 0;
  for (int i = 0; i < n; i++) {
    vector p;
    if (fscanf(input, "%lf %lf %lf", &p.x, &p.y, &p.z) != 3 ||
        !isfinite(p.x) || !isfinite(p.y) || !isfinite(p.z)) {
      free(points);
      return NULL;
    }

    switch (selection) {
    case ALL_POINTS:
    case ALL_POINTS_NOISE:
      if (selection == ALL_POINTS_NOISE)
        p = noisy_point(p, i);
      append_point(points, count, p, strength);
      break;
    case MISSING_ROW:
      if (i < 100 || i > 105)
        append_point(points, count, p, strength);
      break;
    case SPARSE:
      if (i % 3 == 0)
        append_point(points, count, p, strength);
      if (i >= n - 2)
        append_point(points, count, p, strength);
      break;
    case SPARSE_20:
    case SPARSE_20_NOISE:
      if (i % 4 == 0 && i != 4 && i != 24 &&
          (i != 0 || selection == SPARSE_20_NOISE)) {
        vector sample = p;
        if (selection == SPARSE_20_NOISE) {
          sample = (vector){1.1 * p.x, 0.9 * p.y, 1.1 * p.z};
          if (fabs(p.z) < 0.1)
            sample = (vector){p.x + 0.1, p.y - 0.1, p.z + 0.1};
        }
        append_point(points, count, sample, strength);
      }
      if (i >= n - 2) {
        if (selection == SPARSE_20_NOISE) {
          if (i == n - 1)
            p = (vector){1.1 * p.x, 1.1 * p.y, 1.03 * p.z};
          else {
            vscale(0.9, p, p);
          }
        }
        append_point(points, count, p, strength);
      }
      break;
    }
  }
  return points;
}

range_datapoint *read_ascii_xyz_data(const char *filename, int *num_data_points,
                                    double strength_data_force)
{
  *num_data_points = 0;
  FILE *input = fopen(filename, "r");
  if (!input) {
    perror(filename);
    return NULL;
  }
  int count;
  range_datapoint *points = read_xyz_block(input, &count, strength_data_force,
                                          ALL_POINTS);
  fclose(input);
  if (points)
    *num_data_points = count;
  else
    fprintf(stderr, "%s: could not read XYZ data\n", filename);
  return points;
}

int read_hybroid_frames(const char *filename, hybroid *hybroids[],
                               int numhybroids, double strength,
                               enum point_selection selection)
{
  if (numhybroids <= 0)
    return 0;

  FILE *input = fopen(filename, "r");
  if (!input) {
    perror(filename);
    return 0;
  }

  struct xyz_block {
    range_datapoint *points;
    int count;
  } *blocks = calloc((size_t)numhybroids, sizeof(*blocks));
  if (!blocks) {
    fclose(input);
    fprintf(stderr, "%s: could not allocate XYZ data\n", filename);
    return 0;
  }

  int i = 0;
  for (; i < numhybroids; i++) {
    blocks[i].points = read_xyz_block(input, &blocks[i].count, strength, selection);
    if (!blocks[i].points)
      break;
  }
  fclose(input);

  int ok = i == numhybroids;
  if (!ok)
    fprintf(stderr, "%s: could not read XYZ data for model %d\n", filename, i + 1);

  for (int j = 0; j < i; j++) {
    if (ok) {
      free(hybroids[j]->range_data);
      hybroids[j]->range_data = blocks[j].points;
      hybroids[j]->numdatapoints = blocks[j].count;
    } else {
      free(blocks[j].points);
    }
  }
  free(blocks);
  return ok;
}

int read_ascii_xyz_data_hybroids(const char *filename, hybroid *hybroids[],
                                 int numhybroids, double strength)
{
  return read_hybroid_frames(filename, hybroids, numhybroids, strength, ALL_POINTS);
}

int read_ascii_xyz_data_hybroids_missrow(const char *filename, hybroid *hybroids[],
                                         int numhybroids, double strength)
{
  return read_hybroid_frames(filename, hybroids, numhybroids, strength, MISSING_ROW);
}

int read_ascii_xyz_data_hybroids_sparse(const char *filename, hybroid *hybroids[],
                                        int numhybroids, double strength)
{
  return read_hybroid_frames(filename, hybroids, numhybroids, strength, SPARSE);
}

int read_ascii_xyz_data_hybroids_sparse_20(const char *filename, hybroid *hybroids[],
                                           int numhybroids, double strength)
{
  return read_hybroid_frames(filename, hybroids, numhybroids, strength, SPARSE_20);
}

int read_ascii_xyz_data_hybroids_sparse_20_noise(const char *filename,
                                                hybroid *hybroids[],
                                                int numhybroids, double strength)
{
  return read_hybroid_frames(filename, hybroids, numhybroids, strength, SPARSE_20_NOISE);
}

int read_ascii_xyz_data_hybroids_noise(const char *filename, hybroid *hybroids[],
                                       int numhybroids, double strength)
{
  return read_hybroid_frames(filename, hybroids, numhybroids, strength, ALL_POINTS_NOISE);
}

void initialize_datapoints_uv_to_sphere
  (hybroid *h)
{
  int i;
  double u, v, distance, initial_radius = h->sc * h->a1;
  vector p, *t = &h->translation;
  range_datapoint *d, *data = h->range_data;

  for (i = 0; i < h->numdatapoints; i++) {
    d = &data[i];
    vminus(d->position, *t, p);
    compute_nearest_point_on_sphere(&p, &u, &v, 
				    initial_radius, &distance);
    d->u = u; d->v = v;
  }
}
    

void scale_range_data(range_datapoint *data, int num_data_points,
		      double xscale, double yscale, double zscale)
{
  int i;
  vector *p;

  for (i = 0; i < num_data_points; i++) {
    p = &data[i].position;
    p->x *= xscale; p->y *= yscale; p->z *= zscale;
  }
}


void compute_range_data_center_of_gravity
  (hybroid *h, vector *cog)
{
  int i;
  vector *p;
  range_datapoint *data = h->range_data;

  vzeroize(*cog);
  for (i = 0; i < h->numdatapoints; i++) {
    p = &data[i].position;
    vinc(*p, *cog);
  }
  if (h->numdatapoints > 0) {
    vscale(1.0 / h->numdatapoints, *cog, *cog);
  }
}


unsigned char *read_obvius_image(const char *filename, int *xsize, int *ysize)
{
  char path[PATH_MAX];
  int length = snprintf(path, sizeof(path), "%s/desc", filename);
  if (length < 0 || (size_t)length >= sizeof(path))
    return NULL;

  FILE *input = fopen(path, "r");
  if (!input) {
    perror(path);
    return NULL;
  }
  char width[32], height[32], *end;
  int fields = fscanf(input, "%31s %31s", height, width);
  fclose(input);
  if (fields != 2 || strlen(width) == sizeof(width) - 1 ||
      strlen(height) == sizeof(height) - 1)
    return NULL;
  errno = 0;
  long x = strtol(width, &end, 10);
  if (errno || *end || x < 2 || x > INT_MAX)
    return NULL;
  long y = strtol(height, &end, 10);
  if (errno || *end || y < 2 || y > INT_MAX || (size_t)x > SIZE_MAX / (size_t)y)
    return NULL;

  length = snprintf(path, sizeof(path), "%s/data", filename);
  if (length < 0 || (size_t)length >= sizeof(path))
    return NULL;
  input = fopen(path, "rb");
  if (!input) {
    perror(path);
    return NULL;
  }

  size_t size = (size_t)x * (size_t)y;
  unsigned char *buffer = malloc(size);
  int ok = buffer && fread(buffer, 1, size, input) == size;
  fclose(input);
  if (!ok) {
    free(buffer);
    return NULL;
  }
  *xsize = (int)x;
  *ysize = (int)y;
  return buffer;
}
