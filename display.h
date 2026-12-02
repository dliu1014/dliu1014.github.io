#ifndef SUQ_DISPLAY_H
#define SUQ_DISPLAY_H

#include "fdecl.h"

enum display_color {
  BLACK, RED, GREEN, YELLOW, BLUE, MAGENTA, CYAN, WHITE
};

void run_viewer(char *program, fit_scene *scene, void (*advance_frame)(void));
void draw_triangular_mesh(const hybroid *model);
void set_display_color(enum display_color color);

#endif
