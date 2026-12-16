#ifndef MESHIFY_TYPES_H
#define MESHIFY_TYPES_H

#include <limits.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

typedef struct {
	double x,y,z;
} vec3d;

typedef struct {
	int x,y,z;
} vec3i;

/* Largest vertex or face count: every int product on a count (up to 9x, in quadric.c) fits. */
#define MESH_MAX_COUNT (INT_MAX / 9)

/* Fail-closed allocation, niimath's policy (nii_calloc, bwl_malloc): exit rather than hand back
   NULL.  Header-only so MarchingCubes.c's standalone self-test links without meshify.c. */
static inline void *mesh_oom(void *p, size_t count, size_t size) {
	if (!p && count && size) {
		fprintf(stderr, "mesh: out of memory\n");
		exit(EXIT_FAILURE);
	}
	return p;
}
static inline void *mesh_realloc(void *p, size_t count, size_t size) {
	return mesh_oom((size && count > SIZE_MAX / size) ? NULL : realloc(p, count * size), count, size);
}
#define mesh_malloc(count, size) mesh_realloc(NULL, (count), (size))
#define mesh_calloc(count, size) mesh_oom(calloc((count), (size)), (count), (size))   /* calloc checks count*size itself */

#endif /* MESHIFY_TYPES_H */
