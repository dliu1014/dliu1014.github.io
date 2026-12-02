#include "fdecl.h"

enum { MAX_EQUATIONS = 3 * MAX_FIT_JOINTS };

typedef struct joint_endpoint {
  hybroid *body;
  vector arm;
} joint_endpoint;

static vector joint_gap(const constraint *j)
{
  vector gap;
  vminus(j->h1->nodes[j->point1].posit, j->h2->nodes[j->point2].posit, gap);
  return gap;
}

double max_joint_gap(const fit_scene *scene)
{
  double largest = 0.0;
  for (int i = 0; i < scene->joint_count; i++) {
    vector gap = joint_gap(&scene->joints[i]);
    double length = vlength(gap);
    if (!isfinite(length))
      return INFINITY;
    largest = fmax(largest, length);
  }
  return largest;
}

static joint_endpoint endpoint(hybroid *h, int point)
{
  joint_endpoint e = { .body = h };
  vminus(h->nodes[point].posit, h->translation, e.arm);
  return e;
}

/* Linearized endpoint displacement under a unit load at another endpoint. */
static vector point_response(joint_endpoint measured, joint_endpoint loaded,
                             vector force)
{
  vector torque, angular_displacement;
  vcross(loaded.arm, force, torque);
  vcross(torque, measured.arm, angular_displacement);
  vscale(HYBROID_ROTATION_MOBILITY, angular_displacement, angular_displacement);
  vinc(force, angular_displacement);
  vscale(measured.body->dt, angular_displacement, angular_displacement);
  return angular_displacement;
}

int compute_constraint_forces(constraint *joints, int count)
{
  const vector axes[] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
  const double signs[] = {1.0, -1.0};
  joint_endpoint ends[MAX_FIT_JOINTS][2];
  double matrix[MAX_EQUATIONS][MAX_EQUATIONS] = {{0.0}};
  double *rows[MAX_EQUATIONS];
  double rhs[MAX_EQUATIONS], solution[MAX_EQUATIONS], buffer[MAX_EQUATIONS];
  int row_order[MAX_EQUATIONS], column_order[MAX_EQUATIONS];

  if (count == 0)
    return 1;
  if (count < 0 || count > MAX_FIT_JOINTS)
    return 0;

  int equations = 3 * count;
  for (int i = 0; i < count; i++) {
    const constraint *j = &joints[i];
    ends[i][0] = endpoint(j->h1, j->point1);
    ends[i][1] = endpoint(j->h2, j->point2);
    vector gap = joint_gap(j);
    rhs[3*i] = -gap.x;
    rhs[3*i + 1] = -gap.y;
    rhs[3*i + 2] = -gap.z;
  }

  /* Assemble the change in every joint gap from equal and opposite loads. */
  for (int i = 0; i < count; i++) {
    for (int j = 0; j < count; j++) {
      for (int axis = 0; axis < 3; axis++) {
        vector response = {0.0, 0.0, 0.0};
        for (int a = 0; a < 2; a++) {
          for (int b = 0; b < 2; b++) {
            if (ends[i][a].body != ends[j][b].body)
              continue;
            vector motion = point_response(ends[i][a], ends[j][b], axes[axis]);
            vscale(signs[a] * signs[b], motion, motion);
            vinc(motion, response);
          }
        }
        matrix[3*i][3*j + axis] = response.x;
        matrix[3*i + 1][3*j + axis] = response.y;
        matrix[3*i + 2][3*j + axis] = response.z;
      }
    }
  }

  double scale = 0.0;
  for (int i = 0; i < equations; i++)
    scale = fmax(scale, matrix[i][i]);
  if (!(scale > 0.0) || !isfinite(scale))
    return 0;

  /* Redundant joints can describe the same degree of freedom. */
  for (int i = 0; i < equations; i++) {
    rows[i] = matrix[i];
    matrix[i][i] += 1.0e-4 * scale;
    for (int j = 0; j < equations; j++)
      if (!isfinite(matrix[i][j]))
        return 0;
  }
  if (fullPiv(rows, equations, row_order, column_order, 1.0e-12) != 0)
    return 0;
  fullBsv(rows, equations, row_order, column_order, solution, buffer, rhs, 1);

  for (int i = 0; i < equations; i++)
    if (!isfinite(solution[i]))
      return 0;
  for (int i = 0; i < count; i++)
    joints[i].fc = (vector){solution[3*i], solution[3*i + 1], solution[3*i + 2]};
  return 1;
}

static double squared_joint_error(const fit_scene *scene)
{
  double error = 0.0;
  for (int i = 0; i < scene->joint_count; i++) {
    vector gap = joint_gap(&scene->joints[i]);
    error += vdot(gap, gap);
  }
  return error;
}

static void add_load(hybroid *h, int point, vector force)
{
  vector arm, torque;
  vminus(h->nodes[point].posit, h->translation, arm);
  vcross(arm, force, torque);
  vinc(force, h->net_applied_force);
  vinc(torque, h->net_applied_torque);
}

int project_point_constraints(fit_scene *scene)
{
  /* Rebuild the linearization after each correction to account for rotation. */
  for (int pass = 0; pass < 4; pass++) {
    double error = squared_joint_error(scene);
    if (error <= 1.0e-18)
      return 1;
    if (!isfinite(error) || !compute_constraint_forces(scene->joints, scene->joint_count))
      return 0;

    vector position[MAX_FIT_MODELS];
    quaternion orientation[MAX_FIT_MODELS];
    for (int i = 0; i < scene->model_count; i++) {
      hybroid *h = scene->models[i];
      position[i] = h->translation;
      orientation[i] = h->orientation;
      vzeroize(h->net_applied_force);
      vzeroize(h->net_applied_torque);
    }
    for (int i = 0; i < scene->joint_count; i++) {
      const constraint *j = &scene->joints[i];
      vector opposite;
      vscale(-1.0, j->fc, opposite);
      add_load(j->h1, j->point1, j->fc);
      add_load(j->h2, j->point2, opposite);
    }

    /* Dampen a correction if conflicting joints or a large rotation overshoot. */
    int improved = 0;
    for (int attempt = 0; attempt < 8; attempt++) {
      for (int i = 0; i < scene->model_count; i++) {
        hybroid *h = scene->models[i];
        h->translation = position[i];
        h->orientation = orientation[i];
        compute_translation(h);
        compute_rotation(h);
        compute_positions(h);
      }
      if (squared_joint_error(scene) < error) {
        improved = 1;
        break;
      }
      for (int i = 0; i < scene->model_count; i++) {
        hybroid *h = scene->models[i];
        vscale(0.5, h->net_applied_force, h->net_applied_force);
        vscale(0.5, h->net_applied_torque, h->net_applied_torque);
      }
      for (int i = 0; i < scene->joint_count; i++) {
        vscale(0.5, scene->joints[i].fc, scene->joints[i].fc);
      }
    }
    if (!improved) {
      for (int i = 0; i < scene->model_count; i++) {
        hybroid *h = scene->models[i];
        h->translation = position[i];
        h->orientation = orientation[i];
        unit_quaternion_to_rotation_matrix(h->orientation, h->rotation);
        compute_positions(h);
      }
      for (int i = 0; i < scene->joint_count; i++) {
        vzeroize(scene->joints[i].fc);
      }
      return 1;
    }
  }
  return isfinite(max_joint_gap(scene));
}
