#include <GLUT/glut.h>

#include "display.h"

void set_display_color(enum display_color color)
{
  static const GLubyte rgb[][3] = {
    {0, 0, 0}, {255, 0, 0}, {0, 255, 0}, {255, 255, 0},
    {0, 0, 255}, {255, 0, 255}, {0, 255, 255}, {255, 255, 255}
  };
  glColor3ubv(rgb[color]);
}

static void vertex(vector p)
{
  glVertex3d(p.x, p.y, p.z);
}

void draw_cube(double size)
{
  draw_cube_p((vector){0.0, 0.0, 0.0}, size);
}

void draw_cube_p(vector p, double size)
{
  const vector corners[] = {
    {p.x-size, p.y-size, p.z-size}, {p.x+size, p.y-size, p.z-size},
    {p.x+size, p.y+size, p.z-size}, {p.x-size, p.y+size, p.z-size},
    {p.x-size, p.y-size, p.z+size}, {p.x+size, p.y-size, p.z+size},
    {p.x+size, p.y+size, p.z+size}, {p.x-size, p.y+size, p.z+size}
  };
  glBegin(GL_LINES);
  for (int i = 0; i < 4; i++) {
    int next = (i + 1) % 4;
    vertex(corners[i]);
    vertex(corners[next]);
    vertex(corners[i + 4]);
    vertex(corners[next + 4]);
    vertex(corners[i]);
    vertex(corners[i + 4]);
  }
  glEnd();
}

void draw_line_between_points(vector *p1, vector *p2, int color)
{
  glPushAttrib(GL_CURRENT_BIT);
  set_display_color(color);
  glBegin(GL_LINES);
  vertex(*p1);
  vertex(*p2);
  glEnd();
  glPopAttrib();
}

void draw_xyz_axes(double size)
{
  vector origin = {0.0, 0.0, 0.0};
  vector x = {size, 0.0, 0.0}, y = {0.0, size, 0.0}, z = {0.0, 0.0, size};
  draw_line_between_points(&origin, &x, RED);
  draw_line_between_points(&origin, &y, GREEN);
  draw_line_between_points(&origin, &z, BLUE);
}

void draw_vector(vector *v, vector *p, double scale, int color)
{
  vector end;
  vscale(scale, *v, end);
  vinc(*p, end);
  draw_line_between_points(p, &end, color);
}

void display_range_data(range_datapoint *data, int num_data_points)
{
  glBegin(GL_POINTS);
  for (int i = 0; i < num_data_points; i++)
    vertex(data[i].position);
  glEnd();
}

void display_range_data_cube(range_datapoint *data, int num_data_points)
{
  for (int i = 0; i < num_data_points; i++)
    draw_cube_p(data[i].position, 0.016);
}

void display_range_data_hybroids(hybroid *hybroids[], int numhybroids)
{
  for (int i = 0; i < numhybroids; i++)
    display_range_data_cube(hybroids[i]->range_data, hybroids[i]->numdatapoints);
}

void display_range_data_array(unsigned char *array, int xsize, int ysize,
                              double xscale, double yscale, double zscale)
{
  glBegin(GL_POINTS);
  for (int y = 0; y < ysize; y++)
    for (int x = 0; x < xsize; x++, array++)
      glVertex3d(x * xscale, y * yscale, *array * zscale);
  glEnd();
}

void display_bat_spring(vector *bat_position, vector *bat_node_posit)
{
  draw_line_between_points(bat_position, bat_node_posit, MAGENTA);
}

void display_bat_position(vector *p, double size)
{
  glBegin(GL_LINES);
  glVertex3d(p->x-size, p->y, p->z);
  glVertex3d(p->x+size, p->y, p->z);
  glVertex3d(p->x, p->y-size, p->z);
  glVertex3d(p->x, p->y+size, p->z);
  glVertex3d(p->x, p->y, p->z-size);
  glVertex3d(p->x, p->y, p->z+size);
  glEnd();
}

void draw_triangular_mesh(const hybroid *h)
{
  glLineWidth(2.0f);
  for (int i = 0; i < h->numelems; i++) {
    const elem *element = &h->elems[i];
    glBegin(GL_LINE_LOOP);
    for (int j = 0; j < element->nomnodes; j++) {
      vector p;
      vminus(element->vertices[j]->posit, h->translation, p);
      vscale(1.008, p, p);
      vinc(h->translation, p);
      vertex(p);
    }
    glEnd();
  }
  glLineWidth(1.0f);
}

void calc_normal(vector *p1, vector *p2, vector *p3, vector *norm)
{
  vector a, b;
  vminus(*p3, *p1, a);
  vminus(*p2, *p1, b);
  vcross(a, b, *norm);
  double length = vlength(*norm);
  if (length > 0.0) {
    vscale(1.0 / length, *norm, *norm);
  }
}

void draw_elements_flat_shading(hybroid *h)
{
  for (int i = 0; i < h->numnodes; i++) {
    vzeroize(h->nodes[i].average_normal);
  }
  for (int i = 0; i < h->numelems; i++) {
    elem *element = &h->elems[i];
    int count = element->nomnodes;
    for (int j = 0; j < count; j++) {
      node *current = element->vertices[j];
      vector normal;
      calc_normal(&element->vertices[(j + count - 1) % count]->posit,
                  &current->posit, &element->vertices[(j + 1) % count]->posit,
                  &normal);
      vinc(normal, current->average_normal);
    }
  }

  for (int i = 0; i < h->numelems; i++) {
    elem *element = &h->elems[i];
    glBegin(GL_POLYGON);
    for (int j = 0; j < element->nomnodes; j++) {
      node *n = element->vertices[j];
      vector normal;
      vscale(1.0 / n->max_elem_num, n->average_normal, normal);
      glNormal3d(normal.x, normal.y, normal.z);
      vertex(n->posit);
    }
    glEnd();
  }
}
