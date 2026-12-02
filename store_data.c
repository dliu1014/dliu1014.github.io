#include "fdecl.h"

int store_superquadric_nodes(hybroid *h, char *filename)
{
  FILE *output = fopen(filename, "a");
  if (!output) {
    perror(filename);
    return 0;
  }

  int ok = fprintf(output, "%d\n", h->numnodes) > 0;
  for (int i = 0; ok && i < h->numnodes; i++) {
    vector p = h->nodes[i].posit;
    ok = fprintf(output, "%f %f %f\n", p.x, p.y, p.z) > 0;
  }
  return fclose(output) == 0 && ok;
}
