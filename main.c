#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "fdecl.h"
#include "display.h"

static fit_scene scene = {.model_count = 1};
static char **next_frame;
static int remaining_frames;
static int *scene_image;

static int load_frame(const char *filename, double strength)
{
  if (!read_hybroid_frames(filename, scene.models, scene.model_count, strength, scene.samples))
    return 0;

  if (scene.model_count == 1) {
    printf("Loaded %s (%d points)\n", filename, scene.models[0]->numdatapoints);
  } else {
    printf("Loaded %s (model A: %d points, model B: %d points)\n",
           filename, scene.models[0]->numdatapoints, scene.models[1]->numdatapoints);
  }
  fflush(stdout);
  return 1;
}

static void advance_frame(void)
{
  if (remaining_frames > 0) {
    load_frame(*next_frame, 115.0);
    next_frame++;
    remaining_frames--;
  }
}

static void release_models(void)
{
  for (int i = 0; i < scene.model_count; i++)
    free_hybroid(scene.models[i]);
  free(scene_image);
}

static hybroid *load_model(const char *filename)
{
  FILE *input = fopen(filename, "r");
  if (!input) {
    perror(filename);
    return NULL;
  }
  hybroid *h = make_hybroid(input);
  fclose(input);
  if (!h) {
    fprintf(stderr, "Could not initialize model from %s\n", filename);
    return NULL;
  }
  assemble_hybroid_rectangular_mesh(h);
  compute_element_stiffness_matrix(h);
  compute_superquadric_taper_bend(h);
  compute_positions(h);
  return h;
}

static int load_image(const char *filename, double strength)
{
  int width, height;
  unsigned char *bytes = read_obvius_image(filename, &width, &height);
  if (!bytes) {
    fprintf(stderr, "%s: could not read a complete Obvius image (desc and data)\n", filename);
    return 0;
  }
  size_t cells = (size_t)width * height;
  if (cells <= SIZE_MAX / sizeof(*scene_image))
    scene_image = malloc(cells * sizeof(*scene_image));
  if (!scene_image) {
    free(bytes);
    fprintf(stderr, "%s: could not allocate the image force field\n", filename);
    return 0;
  }

  /* The file is row-major while the archived force field is column-major. */
  for (int y = 0; y < height; y++)
    for (int x = 0; x < width; x++)
      scene_image[(size_t)x * height + y] = bytes[(size_t)y * width + x];
  free(bytes);

  for (int i = 0; i < scene.model_count; i++) {
    hybroid *h = scene.models[i];
    h->image = scene_image;
    h->image_xsize = width;
    h->image_ysize = height;
    h->strength_image_force = strength;
  }
  return 1;
}

static int parse_finite(const char *text, double *result)
{
  char *end;
  errno = 0;
  double value = strtod(text, &end);
  if (errno || end == text || *end || !isfinite(value))
    return 0;
  *result = value;
  return 1;
}

static int parse_samples(const char *text, enum point_selection *result)
{
  const char *const names[] = {
    [ALL_POINTS] = "full", [MISSING_ROW] = "missing", [SPARSE] = "sparse",
    [SPARSE_20] = "sparse20", [SPARSE_20_NOISE] = "sparse20-noisy",
    [ALL_POINTS_NOISE] = "noisy"
  };
  for (size_t i = 0; i < sizeof(names) / sizeof(names[0]); i++) {
    if (strcmp(text, names[i]) == 0) {
      *result = (enum point_selection)i;
      return 1;
    }
  }
  return 0;
}

static int parse_integer(const char *text, int minimum, int maximum, int *result)
{
  char *end;
  errno = 0;
  long value = strtol(text, &end, 10);
  if (errno || end == text || *end || value < minimum || value > maximum)
    return 0;
  *result = (int)value;
  return 1;
}

static int read_integer(FILE *input, int minimum, int maximum, int *result)
{
  char text[32];
  return fscanf(input, "%31s", text) == 1 && strlen(text) < sizeof(text) - 1 &&
         parse_integer(text, minimum, maximum, result);
}

static int read_pose(FILE *input, hybroid *h)
{
  vector *p = &h->translation;
  if (fscanf(input, "%lf %lf %lf", &p->x, &p->y, &p->z) != 3 ||
      !isfinite(p->x) || !isfinite(p->y) || !isfinite(p->z))
    return 0;
  compute_positions(h);
  return 1;
}

static int read_joint_file(const char *filename)
{
  FILE *input = fopen(filename, "r");
  if (!input) {
    perror(filename);
    return 0;
  }

  int ok = read_pose(input, scene.models[0]) && read_pose(input, scene.models[1]) &&
           read_integer(input, 1, MAX_FIT_JOINTS, &scene.joint_count);
  for (int i = 0; ok && i < scene.joint_count; i++) {
    constraint *j = &scene.joints[i];
    j->h1 = scene.models[0];
    j->h2 = scene.models[1];
    ok = read_integer(input, 0, j->h1->numnodes - 1, &j->point1) &&
         read_integer(input, 0, j->h2->numnodes - 1, &j->point2);
  }
  char extra;
  if (ok && fscanf(input, " %c", &extra) == 1)
    ok = 0;
  fclose(input);
  if (!ok)
    fprintf(stderr, "%s: expected two translations, a joint count (1–%d), and pairs of valid node indices\n",
            filename, MAX_FIT_JOINTS);
  return ok;
}

static double rms_distance(const hybroid *h)
{
  for (int i = 0; i < h->numnodes; i++) {
    vector p = h->nodes[i].posit;
    if (!isfinite(p.x) || !isfinite(p.y) || !isfinite(p.z))
      return INFINITY;
  }

  double sum_squared = 0.0;
  for (int i = 0; i < h->numdatapoints; i++) {
    double distance;
    if (scene.use_surface) {
      distance = distance_to_mesh_surface(h, h->range_data[i].position);
    } else {
      vector separation;
      nearest_hybroid_node(h, &h->range_data[i].position, &separation, &distance);
    }
    sum_squared += distance * distance;
  }
  return h->numdatapoints ? sqrt(sum_squared / h->numdatapoints) : 0.0;
}

static double table_penetration(void)
{
  double depth = 0.0;
  if (scene.use_table) {
    for (int i = 0; i < scene.model_count; i++)
      for (int n = 0; n < scene.models[i]->numnodes; n++)
        depth = fmax(depth, scene.table_height - scene.models[i]->nodes[n].posit.z);
  }
  return depth;
}

static double rms_local_displacement(const hybroid *h)
{
  double sum = 0.0;
  for (int i = 0; i < h->numnodes; i++) {
    vector d = h->nodes[i].displ;
    sum += vdot(d, d);
  }
  return sqrt(sum / h->numnodes);
}

static int fit_frame(const char *filename, int steps, int has_frame)
{
  double before[MAX_FIT_MODELS], potential[MAX_FIT_MODELS] = {0};
  double twist[MAX_FIT_MODELS], local[MAX_FIT_MODELS];
  double penetration = table_penetration();
  vector initial_position[MAX_FIT_MODELS];
  double gap = max_joint_gap(&scene);
  for (int i = 0; i < scene.model_count; i++) {
    hybroid *h = scene.models[i];
    before[i] = rms_distance(h);
    initial_position[i] = h->translation;
    twist[i] = h->twist;
    local[i] = h->use_neighbor_deformation ? rms_local_displacement(h) : 0.0;
    if (h->image)
      potential[i] = image_potential(h, FIT_IMAGE_BAND);
  }
  for (int step = 0; step < steps; step++) {
    if (!fit_scene_step(&scene)) {
      fprintf(stderr, "%s: could not solve joint forces at step %d\n", filename, step + 1);
      return 0;
    }
  }

  const char *metric = scene.use_surface ? "point-to-surface" : "point-to-node";
  for (int i = 0; i < scene.model_count; i++) {
    hybroid *h = scene.models[i];
    double after = rms_distance(h);
    if (!isfinite(before[i]) || !isfinite(after)) {
      fprintf(stderr, "Fit for %s produced a non-finite distance\n", filename);
      return 0;
    }
    if (scene.model_count == 1 && has_frame) {
      printf("%s: RMS %s distance %.8g -> %.8g (%d steps)\n",
             filename, metric, before[i], after, steps);
    } else {
      vector delta;
      vminus(h->translation, initial_position[i], delta);
      if (h->numdatapoints)
        printf("%s: model %c RMS %s distance %.8g -> %.8g, translation %.8g\n",
               filename, 'A' + i, metric, before[i], after, vlength(delta));
      else
        printf("%s: model %c has no observations, translation %.8g\n",
               filename, 'A' + i, vlength(delta));
    }
    if (h->image)
      printf("%s: model %c mean image potential %.8g -> %.8g\n", filename, 'A' + i,
             potential[i], image_potential(h, FIT_IMAGE_BAND));
    if (h->use_neighbor_deformation)
      printf("%s: model %c RMS local displacement %.8g -> %.8g\n",
             filename, 'A' + i, local[i], rms_local_displacement(h));
    if (h->fit_twist)
      printf("%s: model %c twist %.8g -> %.8g radians\n",
             filename, 'A' + i, twist[i], h->twist);
  }
  if (scene.use_table)
    printf("%s: maximum tabletop penetration %.8g -> %.8g\n",
           filename, penetration, table_penetration());
  if (scene.joint_count)
    printf("%s: largest joint gap %.8g -> %.8g (%d steps, joints %s)\n",
           filename, gap, max_joint_gap(&scene), steps, scene.joints_enabled ? "on" : "off");
  return 1;
}

static void usage(FILE *stream)
{
  fprintf(stream,
          "Usage: suq [OPTIONS] MODEL [FRAME ...]\n"
          "       suq [OPTIONS] --coupled [--free] MODEL_A MODEL_B JOINTS [FRAME ...]\n"
          "Options:\n"
          "  --headless STEPS       fit without opening a window\n"
          "  --surface              match points to bilinear patches\n"
          "  --samples MODE         full, missing, sparse, sparse20, sparse20-noisy, noisy\n"
          "  --neighbors            use neighbor-based local deformation\n"
          "  --twist RADIANS        initialize and fit twist (-pi to pi)\n"
          "  --image DIR            use an Obvius image force field\n"
          "  --image-strength N     set the image force weight (default 120)\n"
          "  --table HEIGHT         apply tabletop contact at world Z=HEIGHT\n");
}

int main(int argc, char *argv[])
{
  int arg = 1, steps = 0, coupled = 0, independent = 0;
  int use_neighbors = 0, use_twist = 0, custom_image_strength = 0;
  const char *image_file = NULL;
  double initial_twist = 0.0, image_strength = 120.0;
  while (arg < argc && strncmp(argv[arg], "--", 2) == 0) {
    const char *flag = argv[arg++];
    if (strcmp(flag, "--help") == 0) {
      usage(stdout);
      return EXIT_SUCCESS;
    }
    if (strcmp(flag, "--") == 0)
      break;
    if (strcmp(flag, "--headless") == 0 && arg < argc &&
        parse_integer(argv[arg], 1, INT_MAX, &steps)) {
      arg++;
    } else if (strcmp(flag, "--surface") == 0) {
      scene.use_surface = 1;
    } else if (strcmp(flag, "--samples") == 0 && arg < argc &&
               parse_samples(argv[arg], &scene.samples)) {
      arg++;
    } else if (strcmp(flag, "--neighbors") == 0) {
      use_neighbors = 1;
    } else if (strcmp(flag, "--twist") == 0 && arg < argc &&
               parse_finite(argv[arg], &initial_twist) && fabs(initial_twist) <= HYBROID_MAX_TWIST) {
      use_twist = 1;
      arg++;
    } else if (strcmp(flag, "--image") == 0 && arg < argc && strncmp(argv[arg], "--", 2) != 0) {
      image_file = argv[arg++];
    } else if (strcmp(flag, "--image-strength") == 0 && arg < argc &&
               parse_finite(argv[arg], &image_strength) && image_strength >= 0.0) {
      custom_image_strength = 1;
      arg++;
    } else if (strcmp(flag, "--table") == 0 && arg < argc &&
               parse_finite(argv[arg], &scene.table_height)) {
      scene.use_table = 1;
      arg++;
    } else if (strcmp(flag, "--coupled") == 0) {
      coupled = 1;
    } else if (strcmp(flag, "--free") == 0) {
      independent = 1;
    } else {
      usage(stderr);
      return EXIT_FAILURE;
    }
  }

  scene.model_count = coupled ? 2 : 1;
  int required = coupled ? 3 : 1;
  if (argc - arg < required || (independent && !coupled) ||
      (custom_image_strength && !image_file) ||
      (scene.samples != ALL_POINTS && argc - arg == required)) {
    usage(stderr);
    return EXIT_FAILURE;
  }

  atexit(release_models);
  for (int i = 0; i < scene.model_count; i++) {
    hybroid *h = load_model(argv[arg++]);
    scene.models[i] = h;
    if (!h)
      return EXIT_FAILURE;
    h->use_neighbor_deformation = use_neighbors;
    if (use_twist) {
      h->fit_twist = 1;
      h->twist = initial_twist;
      compute_superquadric_taper_bend(h);
      compute_positions(h);
    }
  }
  if (image_file && !load_image(image_file, image_strength))
    return EXIT_FAILURE;
  if (coupled) {
    if (!read_joint_file(argv[arg++]))
      return EXIT_FAILURE;
    scene.joints_enabled = !independent;
    if (scene.models[0]->dt == 0.0 && scene.models[1]->dt == 0.0) {
      fprintf(stderr, "A constrained model must have a positive time step\n");
      return EXIT_FAILURE;
    }
  }

  const char *first_frame = arg < argc ? argv[arg++] : NULL;
  if (first_frame && !load_frame(first_frame, 105.0))
    return EXIT_FAILURE;

  next_frame = argv + arg;
  remaining_frames = argc - arg;
  if (steps > 0) {
    if (!fit_frame(first_frame ? first_frame : "Initial model", steps, first_frame != NULL))
      return EXIT_FAILURE;
    for (int i = 0; i < remaining_frames; i++) {
      if (!load_frame(next_frame[i], 115.0) || !fit_frame(next_frame[i], steps, 1))
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
  }

  run_viewer(argv[0], &scene, advance_frame);
  return EXIT_SUCCESS;
}
