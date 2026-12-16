#ifndef MESHIFY_H
#define MESHIFY_H

#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include "meshtypes.h"

/* Outward float box rounding (strictly >= 1 ULP, inline without libm nextafterf) and UB-safe cell clamp */
/* clamp in double first: a finite coordinate past FLT_MAX would become inf, then inf-inf = NaN cell */
static inline float mesh_f(double v) { return (float)(v < -FLT_MAX ? -FLT_MAX : (v > FLT_MAX ? FLT_MAX : v)); }
static inline float mesh_lo_f(double v) { float f = mesh_f(v); return f - (fabsf(f) * 2.5e-7f + 1e-30f); }
static inline float mesh_hi_f(double v) { float f = mesh_f(v); return f + (fabsf(f) * 2.5e-7f + 1e-30f); }
static inline int mesh_clamp_cell(double t, int n) { return t <= 0.0 ? 0 : (t >= n - 1 ? n - 1 : (int)t); }

static inline double mesh_dot3(const double *a, const double *b) { return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]; }
static inline double mesh_orient3(const double *p, const double *q, const double *r, const double *t) {
	double e1[3] = { q[0]-p[0], q[1]-p[1], q[2]-p[2] }, e2[3] = { r[0]-p[0], r[1]-p[1], r[2]-p[2] };
	double n[3] = { e1[1]*e2[2]-e1[2]*e2[1], e1[2]*e2[0]-e1[0]*e2[2], e1[0]*e2[1]-e1[1]*e2[0] };
	return n[0]*(t[0]-p[0]) + n[1]*(t[1]-p[1]) + n[2]*(t[2]-p[2]);
}
/* Faces (s,a,b) and (s,c,d) share s, and ab strictly straddles plane scd: does ab cross scd?
   Allows equality on the opposite edge cd (e2) while keeping edges incident to s (e1, e3) strict. */
static inline int mesh_seg_tri(const double *a, const double *b, const double *s, const double *c, const double *d) {
	double e1 = mesh_orient3(a, b, s, c), e2 = mesh_orient3(a, b, c, d), e3 = mesh_orient3(a, b, d, s);
	return (e1 > 0 && e2 >= 0 && e3 > 0) || (e1 < 0 && e2 <= 0 && e3 < 0);
}
/* Scale-invariant strict straddle check: rejects coplanar round-off noise (|o| <= 1e-12 |n| |v-s|). */
static inline int mesh_straddles(const double *n, const double *s, const double *a, const double *b, double oa, double ob) {
	if (!(oa * ob < 0.0)) return 0;
	double n2 = mesh_dot3(n, n);
	double da[3] = { a[0]-s[0], a[1]-s[1], a[2]-s[2] }, db[3] = { b[0]-s[0], b[1]-s[1], b[2]-s[2] };
	return (oa * oa > 1e-24 * n2 * mesh_dot3(da, da)) && (ob * ob > 1e-24 * n2 * mesh_dot3(db, db));
}

/* Faces (s,a,b) and (s,c,d) share only s, na is (a-s)x(b-s): can they cross away from s?  Then an
   opposite edge pierces the other face.  Orientation signs, never a computed crossing point. */
static inline int mesh_shared_cross(const double *s, const double *a, const double *b, const double *c, const double *d, const double *na) {
	double dc[3] = { c[0]-s[0], c[1]-s[1], c[2]-s[2] }, dd[3] = { d[0]-s[0], d[1]-s[1], d[2]-s[2] };
	if (mesh_straddles(na, s, c, d, mesh_dot3(na, dc), mesh_dot3(na, dd)) && mesh_seg_tri(c, d, s, a, b)) return 1;
	double da[3] = { a[0]-s[0], a[1]-s[1], a[2]-s[2] }, db[3] = { b[0]-s[0], b[1]-s[1], b[2]-s[2] };
	double nb[3] = { dc[1]*dd[2]-dc[2]*dd[1], dc[2]*dd[0]-dc[0]*dd[2], dc[0]*dd[1]-dc[1]*dd[0] };
	return mesh_straddles(nb, s, a, b, mesh_dot3(nb, da), mesh_dot3(nb, db)) && mesh_seg_tri(a, b, s, c, d);
}

typedef struct {
	float isolevel, reduceFraction;
	int originalMC, preSmooth, onlyLargest, fillBubbles, postSmooth, quality, engine, verbose;
	int targetFaces;   /* > 0: absolute face target, applied after duplicate cleanup (overrides reduceFraction) */
} MeshOpts;

/* Shared CLI options (-b -l -n -o -p -q -r -s -v): returns 1 when flag was consumed, -1 on an invalid value. */
int mesh_parse_opt(MeshOpts *o, const char *flag, const char *val);
/* -i d/m/b levels (dark, medium, bright) from 4-class Otsu; 1 when the image has no variability */
int mesh_isolevels(const float *img, int nvox, float lev[3]);
/* Volume (x fastest) -> mesh in world space (sto: sform rows) -> smooth, simplify, save. img is modified. */
int mesh_volume(float *img, const int dim[3], const float sto[3][4], const MeshOpts *o, const char *outnm);
/* One mesh per label 1..max(img); labelFile is "1" (numbers) or a "index;name" text file. */
int mesh_atlas(const float *img, const int dim[3], const float sto[3][4], const char *labelFile, MeshOpts o, const char *outnm);
/* A mesh the caller validated (every index < npt; takes ownership) -> drop duplicate faces, smooth, simplify, save. */
int mesh_arrays(vec3d *pts, vec3i *tris, int npt, int ntri, const MeshOpts *o, const char *outnm);
/* Mesh file (.mz3) in -> mesh_arrays. */
int mesh_file(const char *innm, const char *outnm, const MeshOpts *o);
int read_mz3(const char *fnm, vec3d **verts, vec3i **tris, int *nvert, int *ntri);
bool isMz3(const char *fnm);

void strip_ext(char *fname);
int save_mesh(const char *fnm, vec3i *tris, vec3d *pts, int ntri, int npt, bool isGz);
int meshify(float * img, const int dim[3], int originalMC, float isolevel, vec3i **t, vec3d **p, int *nt, int *np, bool preSmooth, bool onlyLargest, bool fillBubbles, bool verbose);
void apply_sform(vec3i *t, vec3d *p, int nt, int np, const float sto[3][4]);
int mesh_report(vec3i *tris, vec3d *pts, int ntri, int npt, const char *label);
/* Moller 1997 triangle-triangle overlap; coplanar pairs are reported as NOT crossing */
int mesh_tri_tri(const double *v0, const double *v1, const double *v2, const double *u0, const double *u1, const double *u2);
/* grid entry cap: int-indexable, and its byte size must fit size_t on a 32-bit target */
#define MESH_GRID_MAX(T) ((int64_t)((SIZE_MAX / sizeof(T)) < INT_MAX ? (SIZE_MAX / sizeof(T)) : INT_MAX))
int mesh_tri_pair(const int ia[3], const double *pa[3], const int ib[3], const double *pb[3]);
int mesh_grid_crowded(const int *cnt, int64_t ncell, int ntri);
int mesh_self_intersections(vec3i *tris, vec3d *pts, int ntri, int npt, uint8_t *hit);
double clockMsec(void);
long timediff(double startTimeMsec, double endTimeMsec);

#endif /* MESHIFY_H */
