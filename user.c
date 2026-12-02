#include <errno.h>
#include <stdlib.h>

#include <GLUT/glut.h>

#include "display.h"
#include "misc.h"

#define TRANSLATION_RATE 0.01

static fit_scene *scene;
static void (*read_next_frame)(void);
static double inclination, azimuth, distance;
static vector view_translation;
static int active_parameter;
static int mouse_button = -1, last_x, last_y;
static int axis_x, axis_y, axis_z;
static int capture_requested;
static unsigned int capture_number;
static GLuint image_texture;
static GLdouble spring_modelview[16], spring_projection[16], spring_depth;
static GLint spring_viewport[4];

static void reset_view(void)
{
  int has_image = scene->models[0]->image != NULL;
  inclination = has_image ? 29.0 : (scene->use_table ? 64.0 : 90.0);
  azimuth = 0.0;
  distance = scene->model_count == 2 ? 175.0 : (has_image ? 131.0 : 100.0);
  vzeroize(view_translation);
  for (int i = 0; i < scene->model_count; i++) {
    vdec(scene->models[i]->translation, view_translation);
  }
  vscale(1.0 / scene->model_count, view_translation, view_translation);
}

static void resize(int width, int height)
{
  scene->spring_node = NULL;
  glViewport(0, 0, width, height);
  glMatrixMode(GL_PROJECTION);
  glLoadIdentity();
  gluPerspective(1.9, (double)width / Max(height, 1), 5.0, 2000.0);
  glMatrixMode(GL_MODELVIEW);
}

static void capture_frame(void)
{
  GLint viewport[4];
  glGetIntegerv(GL_VIEWPORT, viewport);
  int width = viewport[2], height = viewport[3];
  if (width <= 0 || height <= 0)
    return;

  size_t stride = (size_t)width * 3;
  unsigned char *pixels = calloc((size_t)height, stride);
  if (!pixels) {
    fprintf(stderr, "Could not allocate screenshot buffer\n");
    return;
  }
  glReadBuffer(GL_BACK);
  glPixelStorei(GL_PACK_ALIGNMENT, 1);
  glReadPixels(0, 0, width, height, GL_RGB, GL_UNSIGNED_BYTE, pixels);

  char filename[40];
  FILE *output;
  do {
    snprintf(filename, sizeof(filename), "file-%u.ppm", capture_number++);
    output = fopen(filename, "wbx");
  } while (!output && errno == EEXIST);
  if (!output) {
    perror(filename);
  } else {
    int ok = fprintf(output, "P6\n%d %d\n255\n", width, height) > 0;
    for (int y = height - 1; ok && y >= 0; y--)
      ok = fwrite(pixels + (size_t)y * stride, 1, stride, output) == stride;
    if (fclose(output) != 0 || !ok)
      fprintf(stderr, "Could not write %s\n", filename);
    else {
      printf("Saved %s\n", filename);
      fflush(stdout);
    }
  }
  free(pixels);
}

static void set_view(void)
{
  glLoadIdentity();
  glTranslated(0.0, 0.0, -distance);
  glRotated(-inclination, 1.0, 0.0, 0.0);
  glRotated(-azimuth, 0.0, 0.0, 1.0);
  glTranslated(view_translation.x, view_translation.y, view_translation.z);
}

static void load_image_texture(void)
{
  const hybroid *h = scene->models[0];
  if (!h->image)
    return;
  int width = h->image_xsize, height = h->image_ysize;
  GLint maximum;
  glGetIntegerv(GL_MAX_TEXTURE_SIZE, &maximum);
  if (width > maximum || height > maximum) {
    fprintf(stderr, "Image exceeds the viewer texture limit; image forces remain active\n");
    return;
  }
  unsigned char *pixels = malloc((size_t)width * height);
  if (!pixels) {
    fprintf(stderr, "Could not allocate the image preview\n");
    return;
  }

  for (int y = 0; y < height; y++)
    for (int x = 0; x < width; x++)
      pixels[(size_t)y * width + x] = (unsigned char)h->image[(size_t)x * height + y];

  glGenTextures(1, &image_texture);
  glBindTexture(GL_TEXTURE_2D, image_texture);
  glPixelStorei(GL_UNPACK_ALIGNMENT, 1);
  glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
  glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
  glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
  glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
  glTexImage2D(GL_TEXTURE_2D, 0, GL_LUMINANCE, width, height, 0,
               GL_LUMINANCE, GL_UNSIGNED_BYTE, pixels);
  free(pixels);
}

static void draw_image_plane(void)
{
  if (!image_texture)
    return;
  const hybroid *h = scene->models[0];
  double scale = image_pixels_per_unit(h);
  double x = (h->image_xsize - 1) / (2.0 * scale);
  double y = (h->image_ysize - 1) / (2.0 * scale);
  double s = 0.5 / h->image_xsize, t = 0.5 / h->image_ysize;

  glEnable(GL_TEXTURE_2D);
  glBindTexture(GL_TEXTURE_2D, image_texture);
  glColor3d(0.47, 0.52, 0.57);
  glBegin(GL_QUADS);
  glTexCoord2d(s, t);         glVertex3d(-x, -y, 0.0);
  glTexCoord2d(1.0 - s, t);   glVertex3d( x, -y, 0.0);
  glTexCoord2d(1.0 - s, 1.0 - t); glVertex3d( x,  y, 0.0);
  glTexCoord2d(s, 1.0 - t);   glVertex3d(-x,  y, 0.0);
  glEnd();
  glDisable(GL_TEXTURE_2D);
}

static void draw_table(void)
{
  double z = scene->table_height;
  glColor3ub(81, 92, 153);
  glBegin(GL_LINES);
  for (int i = -6; i <= 6; i++) {
    double p = i * 0.5;
    glVertex3d(-3, p, z); glVertex3d(3, p, z);
    glVertex3d(p, -3, z); glVertex3d(p, 3, z);
  }
  glEnd();
}

static void render(void)
{
  glClear(GL_COLOR_BUFFER_BIT);
  set_view();
  draw_image_plane();
  if (scene->use_table)
    draw_table();
  for (int i = 0; i < scene->model_count; i++) {
    hybroid *h = scene->models[i];
    set_display_color(i == 0 ? CYAN : GREEN);
    draw_triangular_mesh(h);
    set_display_color(RED);
    display_range_data_cube(h->range_data, h->numdatapoints);
  }
  for (int i = 0; i < scene->joint_count; i++) {
    const constraint *j = &scene->joints[i];
    vector *a = &j->h1->nodes[j->point1].posit;
    vector *b = &j->h2->nodes[j->point2].posit;
    if (scene->joints_enabled)
      draw_line_between_points(a, b, YELLOW);
    set_display_color(YELLOW);
    draw_cube_p(*a, 0.035);
    draw_cube_p(*b, 0.035);
  }
  if (scene->spring_node) {
    draw_line_between_points(&scene->spring_node->posit, &scene->spring_target, MAGENTA);
    set_display_color(MAGENTA);
    draw_cube_p(scene->spring_target, 0.025);
  }
  if (capture_requested) {
    capture_frame();
    capture_requested = 0;
  }
  glutSwapBuffers();
}

static void tick(int unused)
{
  (void)unused;
  if (!fit_scene_step(scene)) {
    fprintf(stderr, "Could not solve joint forces\n");
    exit(EXIT_FAILURE);
  }
  glutPostRedisplay();
  glutTimerFunc(16, tick, 0);
}

static void function_key(int key, int x, int y)
{
  (void)x;
  (void)y;
  if (key == GLUT_KEY_F1)
    read_next_frame();
  else if (key == GLUT_KEY_F2)
    capture_requested = 1;
  glutPostRedisplay();
}

static void set_axis(unsigned char key, int held)
{
  switch (key) {
  case 'x': case 'X': axis_x = held; break;
  case 'y': case 'Y': axis_y = held; break;
  case 'z': case 'Z': axis_z = held; break;
  }
}

static void key_down(unsigned char key, int x, int y)
{
  (void)x;
  (void)y;
  if (key == 27)
    exit(EXIT_SUCCESS);
  if ((key == 'j' || key == 'J') && scene->joint_count) {
    scene->joints_enabled = !scene->joints_enabled;
    printf("Joints %s\n", scene->joints_enabled ? "on" : "off");
    fflush(stdout);
  }
  set_axis(key, 1);
}

static void key_up(unsigned char key, int x, int y)
{
  (void)x;
  (void)y;
  set_axis(key, 0);
}

static void spring_window_point(int x, int y, double *column, double *row)
{
  *column = spring_viewport[0] +
            (double)x * spring_viewport[2] / Max(glutGet(GLUT_WINDOW_WIDTH), 1);
  *row = spring_viewport[1] + spring_viewport[3] - 1.0 -
         (double)y * spring_viewport[3] / Max(glutGet(GLUT_WINDOW_HEIGHT), 1);
}

static void move_spring(int x, int y)
{
  double column, row;
  spring_window_point(x, y, &column, &row);
  vector target;
  if (gluUnProject(column, row, spring_depth, spring_modelview, spring_projection,
                   spring_viewport, &target.x, &target.y, &target.z))
    scene->spring_target = target;
}

static void start_spring(int x, int y)
{
  set_view();
  glGetDoublev(GL_MODELVIEW_MATRIX, spring_modelview);
  glGetDoublev(GL_PROJECTION_MATRIX, spring_projection);
  glGetIntegerv(GL_VIEWPORT, spring_viewport);

  double column, row;
  spring_window_point(x, y, &column, &row);
  double best = 18.0 * 18.0;
  scene->spring_node = NULL;
  spring_depth = 1.0;
  for (int i = 0; i < scene->model_count; i++) {
    hybroid *h = scene->models[i];
    for (int n = 0; n < h->numnodes; n++) {
      node *candidate = &h->nodes[n];
      vector p = candidate->posit;
      GLdouble px, py, depth;
      if (!gluProject(p.x, p.y, p.z, spring_modelview, spring_projection,
                      spring_viewport, &px, &py, &depth) || depth < 0.0 || depth > 1.0)
        continue;
      double squared = (column - px) * (column - px) + (row - py) * (row - py);
      if (squared < best || (squared == best && scene->spring_node && depth < spring_depth)) {
        best = squared;
        spring_depth = depth;
        scene->spring_node = candidate;
      }
    }
  }
  if (scene->spring_node) {
    scene->spring_normal = (vector){spring_modelview[2], spring_modelview[6],
                                    spring_modelview[10]};
    scene->spring_target = scene->spring_node->posit;
    move_spring(x, y);
  }
}

static void mouse(int button, int state, int x, int y)
{
  scene->spring_node = NULL;
  mouse_button = state == GLUT_DOWN ? button : -1;
  if (mouse_button == GLUT_LEFT_BUTTON && (glutGetModifiers() & GLUT_ACTIVE_SHIFT)) {
    mouse_button = -1;
    start_spring(x, y);
  }
  last_x = x;
  last_y = y;
  if (mouse_button == GLUT_MIDDLE_BUTTON)
    active_parameter = 0;
}

static void edit_parameter(double delta)
{
  hybroid *model = scene->models[0];
  struct parameter {
    double *value;
    double min, max;
  } parameters[] = {
    {&model->sc, 0.00001, HUGE_VAL},
    {&model->a1, 0.0, 1.0},
    {&model->a2, 0.0, 1.0},
    {&model->a3, 0.00001, 1.0},
    {&model->e1, 0.0, 3.0},
    {&model->e2, 0.0, 3.0},
    {&model->tapx, -2.0, 2.0},
    {&model->tapy, -2.0, 2.0},
    {&model->bend1, -4.0, 4.0},
    {&model->bend2, -1.0, 1.0},
    {&model->bend3, 0.1, 1.0},
    {&model->twist, -HYBROID_MAX_TWIST, HYBROID_MAX_TWIST}
  };
  struct parameter p = parameters[active_parameter - 1];
  *p.value = Limit(*p.value + delta, p.min, p.max);
  compute_superquadric_taper_bend(model);
  compute_positions(model);
}

static void drag(int x, int y)
{
  double dx = x - last_x, dy = last_y - y;
  last_x = x;
  last_y = y;

  if (scene->spring_node) {
    move_spring(x, y);
  } else if (mouse_button == GLUT_MIDDLE_BUTTON) {
    azimuth -= 0.1 * dx;
    inclination += 0.1 * dy;
  } else if (mouse_button == GLUT_LEFT_BUTTON) {
    if (active_parameter) {
      edit_parameter(0.01 * dy);
    } else if (!axis_x && !axis_y && !axis_z) {
      distance = Max(distance + dx + dy, 10.0);
    } else {
      if (axis_x) view_translation.x += TRANSLATION_RATE * dx;
      if (axis_y) view_translation.y += TRANSLATION_RATE * (axis_x ? dy : dx);
      if (axis_z) view_translation.z += TRANSLATION_RATE * dy;
    }
  }
  glutPostRedisplay();
}

static void select_parameter(int item)
{
  active_parameter = item;
}

static void select_action(int item)
{
  if (item == 1) {
    active_parameter = 0;
    reset_view();
  } else {
    exit(EXIT_SUCCESS);
  }
}

void run_viewer(char *program, fit_scene *model_scene, void (*advance_frame)(void))
{
  int argc = 1;
  char *argv[] = {program, NULL};
  scene = model_scene;
  read_next_frame = advance_frame;
  reset_view();

  glutInit(&argc, argv);
  glutInitDisplayMode(GLUT_RGB | GLUT_DOUBLE);
  glutInitWindowSize(720, 540);
  glutCreateWindow(scene->joint_count ? "Coupled superquadrics" : "Superquadric");
  load_image_texture();
  glClearColor(0.0f, 0.0f, 30.0f / 255.0f, 1.0f);
  glutIgnoreKeyRepeat(1);
  glutDisplayFunc(render);
  glutReshapeFunc(resize);
  glutKeyboardFunc(key_down);
  glutKeyboardUpFunc(key_up);
  glutSpecialFunc(function_key);
  glutMouseFunc(mouse);
  glutMotionFunc(drag);

  int parameter_menu = glutCreateMenu(select_parameter);
  const char *labels[] = {"Scale", "X size", "Y size", "Z size",
                          "Latitude exponent", "Longitude exponent",
                          "X taper", "Y taper", "Bend amplitude",
                          "Bend offset", "Bend frequency", "Twist"};
  for (int i = 0; i < (int)(sizeof(labels) / sizeof(labels[0])); i++)
    glutAddMenuEntry(labels[i], i + 1);
  glutCreateMenu(select_action);
  glutAddSubMenu("Superquadric Parameters", parameter_menu);
  glutAddMenuEntry("Reset Viewpoint", 1);
  glutAddMenuEntry("Quit", 2);
  glutAttachMenu(GLUT_RIGHT_BUTTON);

  glutTimerFunc(16, tick, 0);
  glutMainLoop();
}
