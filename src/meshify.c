#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include "print.h"
#ifdef _MSC_VER

#else
#include <unistd.h>
#endif
#include <time.h>
#ifdef HAVE_ZLIB
#include <zlib.h>
#ifdef HAVE_JSON
#include "cJSON.h"
#endif
#endif
#include "meshify.h"
#ifdef HAVE_FORMATS
#include "base64.h" //required for GIfTI
#endif
#include "bwlabel.h"
#include "meshtypes.h"
#include "quadric.h"
#include "radixsort.h"
#ifdef USE_CLASSIC_CUBES
#include "oldcubes.h"
#else
#include "MarchingCubes.h"
#endif

#ifndef MIN
#define MIN(a, b) (((a) < (b)) ? (a) : (b))
#define MAX(a, b) (((a) > (b)) ? (a) : (b))
#endif

static double sqr(double x) {
	return x * x;
}

static double dx(vec3d p0, vec3d p1) {
	return sqrt(sqr(p0.x - p1.x) + sqr(p0.y - p1.y) + sqr(p0.z - p1.z));
}

static int unify_vertices(vec3d **inpt, vec3i *tris, int npt, int ntri, bool verbose) {
	double startTime = clockMsec();
	vec3d *pts = *inpt;
	float *dx_in = (float *)mesh_malloc(npt, sizeof(float));
	float *dx_out = (float *)mesh_malloc(npt, sizeof(float));
	uint32_t *idx_in = (uint32_t *)mesh_malloc(npt, sizeof(uint32_t));
	uint32_t *idx_out = (uint32_t *)mesh_malloc(npt, sizeof(uint32_t));
	int *old2new = (int *)mesh_malloc(npt, sizeof(int));
	vec3d ref = pts[0];
	for (int i = 0; i < npt; i++) {
		dx_in[i] = dx(ref, pts[i]);
		idx_in[i] = i;
		old2new[i] = -1;
	}
	radix11sort_f32(dx_in, dx_out, idx_in, idx_out, npt);
	free(dx_in);
	free(idx_in);
	const float tol = 0.00001f;
	int nnew = 0;
	for (int i = 0; i < npt; i++) {
		int vi = idx_out[i];
		if (old2new[vi] >= 0)
			continue;
		vec3d pti = pts[vi];
		float di = dx_out[i];
		old2new[vi] = nnew;
		for (int j = i + 1; j < npt; j++) {
			if ((dx_out[j] - di) >= tol)
				break;
			int vj = idx_out[j];
			if (old2new[vj] < 0 && dx(pti, pts[vj]) < tol)
				old2new[vj] = nnew;
		}
		nnew++;
	}
	free(dx_out);
	free(idx_out);
	if (npt == nnew) {
		if (verbose)
			printf("Unify vertices found no shared vertices\n");
		free(old2new);
		return npt;
	}
	for (int i = 0; i < ntri; i++) {
		tris[i].x = old2new[tris[i].x];
		tris[i].y = old2new[tris[i].y];
		tris[i].z = old2new[tris[i].z];
	}
	vec3d *newpts = (vec3d *)mesh_malloc(nnew, sizeof(vec3d));
	char *written = (char *)mesh_calloc(nnew, sizeof(char));
	for (int i = 0; i < npt; i++) {
		int ni = old2new[i];
		if (!written[ni]) {
			newpts[ni] = pts[i];
			written[ni] = 1;
		}
	}
	free(written);
	free(*inpt);
	*inpt = newpts;
	free(old2new);
	if (verbose)
		printf("vertex welding %d -> %d: %ld ms\n", npt, nnew, timediff(startTime, clockMsec()));
	return nnew;
}


#ifndef FLT_EPSILON
#define FLT_EPSILON 1.19209290e-07F // float
// #define DBL_EPSILON 2.2204460492503131e-16 // double
#endif

static bool degenerate(const vec3d *pts, vec3i t) {
	if (t.x == t.y || t.x == t.z || t.y == t.z)
		return true;
	// sorted lengths a >= b >= c
	double l = dx(pts[t.x], pts[t.y]);
	double m = dx(pts[t.x], pts[t.z]);
	double n = dx(pts[t.y], pts[t.z]);
	double c = fmin(fmin(l, m), n);
	double a = fmax(fmax(l, m), n);
	double b = l + m + n - a - c;
	if ((c - (a - b)) <= 0.0)
		return true;
	// Heron's formula rejects triangles of tiny area (scaled area improves the watertight check):
	//  Kahan, Miscalculating Area and Angles of a Needle-like Triangle
	//  https://people.eecs.berkeley.edu/~wkahan/Triangle.pdf
	double area4 = 0.25 * sqrt((a + (b + c)) * (c - (a - b)) * (c + (a - b)) * (a + (b - c)));
	return area4 < 1e-10 * (a * b);
}

static int remove_degenerate_triangles(vec3d *pts, vec3i *tris, int ntri, bool verbose) {
	// reduces the number of triangles in place, number of vertices unchanged
	double startTime = clockMsec();
	int newtri = 0;
	for (int i = 0; i < ntri; i++)
		if (!degenerate(pts, tris[i]))
			tris[newtri++] = tris[i];
	if (verbose && newtri < ntri)
		printf("remove degenerate triangles %d -> %d: %ld ms\n", ntri, newtri, timediff(startTime, clockMsec()));
	return newtri;
}

static int quick_smooth(float *img, int nx, int ny, int nz) {
	if ((nx < 5) || (ny < 5) || (nz < 5))
		return EXIT_FAILURE;
	int nvox = nx * ny * nz;
	float *tmp = (float *)mesh_malloc(nvox, sizeof(float));
	const double k0 = 0.45, k1 = 0.225, k2 = 0.05;   /* double, as before: float constants changed -p 1 output */
	int nxy = nx * ny, nxy2 = nxy * 2, nx2 = nx * 2;
	/* x pass: img -> tmp (x innermost, sequential) */
	for (int z = 0; z < nz; z++) {
		for (int y = 0; y < ny; y++) {
			int zy = y * nx + z * nxy;
			const float *s = img + zy;
			float *d = tmp + zy;
			d[0] = s[0]; d[1] = s[1];
			for (int x = 2; x < nx - 2; x++)
				d[x] = s[x - 2] * k2 + s[x - 1] * k1 + s[x] * k0 + s[x + 1] * k1 + s[x + 2] * k2;
			d[nx - 2] = s[nx - 2]; d[nx - 1] = s[nx - 1];
		}
	}
	/* y pass: tmp -> img (x innermost, sequential) */
	for (int z = 0; z < nz; z++) {
		int zoff = z * nxy;
		memcpy(img + zoff, tmp + zoff, (size_t)(2 * nx) * sizeof(float));
		for (int y = 2; y < ny - 2; y++) {
			const float *s = tmp + zoff + y * nx;
			float *d = img + zoff + y * nx;
			for (int x = 0; x < nx; x++)
				d[x] = s[x - nx2] * k2 + s[x - nx] * k1 + s[x] * k0 + s[x + nx] * k1 + s[x + nx2] * k2;
		}
		memcpy(img + zoff + (ny - 2) * nx, tmp + zoff + (ny - 2) * nx, (size_t)(2 * nx) * sizeof(float));
	}
	/* z pass: img -> tmp, then one copy back */
	memcpy(tmp, img, (size_t)(2 * nxy) * sizeof(float));
	for (int z = 2; z < nz - 2; z++) {
		const float *s = img + z * nxy;
		float *d = tmp + z * nxy;
		for (int i = 0; i < nxy; i++)
			d[i] = s[i - nxy2] * k2 + s[i - nxy] * k1 + s[i] * k0 + s[i + nxy] * k1 + s[i + nxy2] * k2;
	}
	memcpy(tmp + (nz - 2) * nxy, img + (nz - 2) * nxy, (size_t)(2 * nxy) * sizeof(float));
	memcpy(img, tmp, (size_t)nvox * sizeof(float));
	free(tmp);
	return EXIT_SUCCESS;
}

static void dilate(float *img, const int dim[3]) { // 26-neighbor dilation of a binary mask
	int nx = dim[0];
	int ny = dim[1];
	int nz = dim[2];
	int nxy = nx * ny;
	int nvox = nx * ny * nz;
	uint8_t *mask = (uint8_t *)mesh_calloc(nvox, sizeof(uint8_t));
	int k[26], numk = 0;
	for (int z = -1; z <= 1; z++)
		for (int y = -1; y <= 1; y++)
			for (int x = -1; x <= 1; x++)
				if (x || y || z)
					k[numk++] = x + (y * nx) + (z * nxy);
	for (int z = 1; z < (nz - 1); z++) {
		for (int y = 1; y < (ny - 1); y++) {
			int iyz = (z * nxy) + (y * nx);
			for (int x = 1; x < (nx - 1); x++) {
				int vx = iyz + x;
				for (int n = 0; n < numk; n++)
					if (img[vx + k[n]] > 0) {
						mask[vx] = 1;
						break;
					}
			}
		}
	}
	for (int v = 0; v < nvox; v++)
		if (mask[v])
			img[v] = 1;
	free(mask);
}

double clockMsec(void) { // return milliseconds since midnight
#ifdef _MSC_VER
	clock_t t = clock();
	return (double)((double)t) / (CLOCKS_PER_SEC / 1000.0);
#else
#ifdef __MINGW32__ // issue 4
	time_t seconds_since_midnight = time(NULL) % 86400;
	return seconds_since_midnight;
#else
	struct timespec _t;
	clock_gettime(CLOCK_MONOTONIC, &_t);
	return _t.tv_sec * 1000.0 + (_t.tv_nsec / 1.0e6);
#endif
#endif
}

long timediff(double startTimeMsec, double endTimeMsec) {
	return round(endTimeMsec - startTimeMsec);
}

int meshify(float *img, const int dim[3], int originalMC, float isolevel, vec3i **t, vec3d **p, int *nt, int *np, bool preSmooth, bool onlyLargest, bool fillBubbles, bool verbose) {
	// img: input volume, x fastest; modified in place
	// isolevel: air/surface threshold
	// t: triangle indices e.g. [0,1,3] indicates triangle composed of vertices 0,1,3
	// p: 3D points, aka vertices
	// nt: number of triangles, aka faces
	// np: number of points
	int NX = dim[0];
	int NY = dim[1];
	int NZ = dim[2];
	if (NX < 2 || NY < 2 || NZ < 2 || (int64_t)NX * NY * NZ > INT_MAX) {
		printf("Error: mesh needs 2..%d voxels per dimension (%dx%dx%d)\n", INT_MAX, NX, NY, NZ);
		return EXIT_FAILURE;
	}
	int nvox = NX * NY * NZ;
	// intensity range of finite voxels. A non-finite voxel becomes the nearest finite extreme:
	// NaN and -Inf are background.  (A NaN corner made marching cubes emit vertex index -1, and
	// an Inf one interpolates to an Inf/NaN vertex.)
	float mx = -FLT_MAX;
	float mn = FLT_MAX;
	int nonfinite = 0;
	for (int i = 0; i < nvox; i++) {
		if (!isfinite(img[i])) {
			nonfinite++;
			continue;
		}
		mx = fmaxf(mx, img[i]);
		mn = fminf(mn, img[i]);
	}
	if (!(mn < mx)) {
		printf("Error: No variability in image intensity.\n");
		return EXIT_FAILURE;
	}
	if (nonfinite)
		for (int i = 0; i < nvox; i++)
			if (!isfinite(img[i]))
				img[i] = (img[i] > 0) ? mx : mn;
	// preSmooth: Gaussian blur to soften image
	if (preSmooth) {
		double startTime = clockMsec();
		if (quick_smooth(img, NX, NY, NZ) == EXIT_SUCCESS) {
			mx = mn = img[0];
			for (int i = 0; i < nvox; i++) {
				mx = fmaxf(mx, img[i]);
				mn = fminf(mn, img[i]);
			}
		}
		if (verbose)
			printf("pre-smooth: %ld ms\n", timediff(startTime, clockMsec()));
	}
	if (!(isolevel > mn && isolevel <= mx)) {
		isolevel = 0.5 * (mn + mx);
		printf("Suggested isolevel out of range. Intensity range %g..%g, setting isolevel to %g\n", mn, mx, isolevel);
	}
	if (verbose)
		printf("intensity range %g..%g, isolevel %g\n", mn, mx, isolevel);
	//(optional) fill bubbles and only extract largest contiguous object
	if ((onlyLargest) || (fillBubbles)) {
		double startTime = clockMsec();
		float *mask = (float *)mesh_calloc(nvox, sizeof(float));
		size_t sdim[3] = {(size_t)NX, (size_t)NY, (size_t)NZ};
		for (int i = 0; i < nvox; i++)
			if (img[i] >= isolevel)
				mask[i] = 1;
		bwlabel(mask, 18, sdim, onlyLargest, fillBubbles);
		if (fillBubbles) {
			for (int i = 0; i < nvox; i++)
				if (mask[i] != 0)
					img[i] = fmax(img[i], isolevel);
		}
		if (onlyLargest) {
			dilate(mask, dim); // expand by one voxel to preserve subvoxel edges
			for (int i = 0; i < nvox; i++)
				if (mask[i] == 0)
					img[i] = mn;
		}
		free(mask);
		if (verbose)
			printf("voxel clustering (largest cluster, bubbles): %ld ms\n", timediff(startTime, clockMsec()));
	}
	// edge darken
	float edgeMax = mn + 0.75 * (isolevel - mn);   /* 0.75 * (mn + isolevel) exceeded isolevel when mn > 0 and opened the surface */
	int vx = 0;
	int lo[3] = {NX, NY, NZ};
	int hi[3] = {0, 0, 0};
	for (int z = 0; z < NZ; z++) // darken edges
		for (int y = 0; y < NY; y++)
			for (int x = 0; x < NX; x++) {
				if (img[vx] >= isolevel) {
					lo[0] = MIN(x, lo[0]);
					lo[1] = MIN(y, lo[1]);
					lo[2] = MIN(z, lo[2]);
					hi[0] = MAX(x, hi[0]);
					hi[1] = MAX(y, hi[1]);
					hi[2] = MAX(z, hi[2]);
				}
				if ((x == 0) || (y == 0) || (z == 0) || (x == (NX - 1)) || (y == (NY - 1)) || (z == (NZ - 1)))
					img[vx] = fminf(edgeMax, img[vx]);
				vx++;
			}
	for (int i = 0; i < 3; i++) {
		lo[i] = MAX(lo[i] - 1, 0);
		hi[i] = MIN(hi[i] + 2, dim[i]);
	}
	double startTimeMC = clockMsec();
	vec3d *pts = NULL;
	vec3i *tris = NULL;
	int ntri;
	int npt;
	if (marchingCubes(img, dim, lo, hi, originalMC, isolevel, &pts, &tris, &npt, &ntri) != EXIT_SUCCESS)
		return EXIT_FAILURE;
	if (verbose)
		printf("marching cubes (%dx%dx%d): %ld ms\n", NX, NY, NZ, timediff(startTimeMC, clockMsec()));
	npt = unify_vertices(&pts, tris, npt, ntri, verbose);
	ntri = remove_degenerate_triangles(pts, tris, ntri, verbose);
	if (npt < 3 || ntri < 1) {
		free(pts);
		free(tris);
		return EXIT_FAILURE;
	}
	*t = tris;
	*p = pts;
	*nt = ntri;
	*np = npt;
	return EXIT_SUCCESS;
}

/* ================================ mesh quality report =======================================
 * Topology from an edge hash (holes = boundary edges, non-manifold = edges with >2 faces, vertex
 * umbrellas that split into more than one fan), connectivity and genus from Euler's formula, and
 * self-intersections by Moller's 1997 triangle-triangle test on a uniform grid.  No dependencies.
 * Counts TRIANGLES that intersect, not pairs, so grid double-visits need no dedupe. */

typedef struct { uint64_t key; int32_t n; } mc_edge;

static uint64_t mc_ekey(int a, int b) {
	return a < b ? ((uint64_t)a << 32) | (uint32_t)b : ((uint64_t)b << 32) | (uint32_t)a;
}

static mc_edge *mc_efind(mc_edge *h, size_t cap, uint64_t key) {   /* open addressing, key 0 = empty */
	size_t i = (size_t)((key * 0x9E3779B97F4A7C15ull) >> 20) & (cap - 1);
	while (h[i].key && h[i].key != key) i = (i + 1) & (cap - 1);
	return h + i;
}

static int mc_find(int *uf, int i) { while (uf[i] != i) { uf[i] = uf[uf[i]]; i = uf[i]; } return i; }
static void mc_union(int *uf, int a, int b) { a = mc_find(uf, a); b = mc_find(uf, b); if (a != b) uf[a] = b; }

/* Moller: do triangles (v0,v1,v2) and (u0,u1,u2) intersect?  Coplanar pairs are ignored --
   ponytail: a coplanar overlap on a marching-cubes surface is a degenerate fold, vanishingly rare,
   and the 2D case is a page of code for it. */
static void mc_sub(const double *a, const double *b, double *o) { o[0]=a[0]-b[0]; o[1]=a[1]-b[1]; o[2]=a[2]-b[2]; }
static void mc_cross(const double *a, const double *b, double *o) {
	o[0]=a[1]*b[2]-a[2]*b[1]; o[1]=a[2]*b[0]-a[0]*b[2]; o[2]=a[0]*b[1]-a[1]*b[0]; }
static double mc_dot(const double *a, const double *b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }

/* interval of a triangle's projection onto the intersection line, given signed distances d */
static int mc_interval(double p0, double p1, double p2, double d0, double d1, double d2, double *lo, double *hi) {
	double a, b;
	if (d0 * d1 > 0.0) { a = p2 + (p0 - p2) * d2 / (d2 - d0); b = p2 + (p1 - p2) * d2 / (d2 - d1); }
	else if (d0 * d2 > 0.0) { a = p1 + (p0 - p1) * d1 / (d1 - d0); b = p1 + (p2 - p1) * d1 / (d1 - d2); }
	else if (d1 * d2 > 0.0 || d0 != 0.0) { a = p0 + (p1 - p0) * d0 / (d0 - d1); b = p0 + (p2 - p0) * d0 / (d0 - d2); }
	else if (d1 != 0.0) { a = p1 + (p0 - p1) * d1 / (d1 - d0); b = p1 + (p2 - p1) * d1 / (d1 - d2); }
	else if (d2 != 0.0) { a = p2 + (p0 - p2) * d2 / (d2 - d0); b = p2 + (p1 - p2) * d2 / (d2 - d1); }
	else return 0;   /* coplanar */
	*lo = MIN(a, b); *hi = MAX(a, b);
	return 1;
}

int mesh_tri_tri(const double *v0, const double *v1, const double *v2,
	const double *u0, const double *u1, const double *u2) {
	double e1[3], e2[3], n1[3], n2[3], d[3], dv[3], du[3], lo1, hi1, lo2, hi2, mx;
	int i;
	mc_sub(v1, v0, e1); mc_sub(v2, v0, e2); mc_cross(e1, e2, n1);
	{ double d1 = -mc_dot(n1, v0);
	  dv[0] = mc_dot(n1, u0) + d1; dv[1] = mc_dot(n1, u1) + d1; dv[2] = mc_dot(n1, u2) + d1; }
	if ((dv[0] > 0 && dv[1] > 0 && dv[2] > 0) || (dv[0] < 0 && dv[1] < 0 && dv[2] < 0)) return 0;
	mc_sub(u1, u0, e1); mc_sub(u2, u0, e2); mc_cross(e1, e2, n2);
	{ double d2 = -mc_dot(n2, u0);
	  du[0] = mc_dot(n2, v0) + d2; du[1] = mc_dot(n2, v1) + d2; du[2] = mc_dot(n2, v2) + d2; }
	if ((du[0] > 0 && du[1] > 0 && du[2] > 0) || (du[0] < 0 && du[1] < 0 && du[2] < 0)) return 0;
	mc_cross(n1, n2, d);
	mx = fabs(d[0]); i = 0;
	if (fabs(d[1]) > mx) { mx = fabs(d[1]); i = 1; }
	if (fabs(d[2]) > mx) i = 2;
	if (!mc_interval(v0[i], v1[i], v2[i], du[0], du[1], du[2], &lo1, &hi1)) return 0;
	if (!mc_interval(u0[i], u1[i], u2[i], dv[0], dv[1], dv[2], &lo2, &hi2)) return 0;
	return hi1 >= lo2 && hi2 >= lo1;
}

/* Self-intersecting triangles: uniform grid over triangle AABBs, Moller tri-tri on cell-mates that
   share no vertex (coplanar overlap is deliberately not counted).  hit[t] = 1 for each crossing
   triangle.  Returns their count, or -1 when the grid did not fit in memory. */
/* Pairs per cell are quadratic: faces piled on one point (a collapsed transform, a hostile file)
   made a grid scan take hours.  MEASURED: brain, atlas and MNI meshes, smoothed and simplified,
   have 25-50 cell-mate pairs per face; beyond ~100x that a grid user gives up. cnt[1..ncell]. */
int mesh_grid_crowded(const int *cnt, int64_t ncell, int ntri) {
	int64_t pairs = 0;
	for (int64_t i = 1; i <= ncell; i++) pairs += (int64_t)cnt[i] * (cnt[i] - 1) / 2;
	return pairs > 4096 * (int64_t)ntri + 65536;
}

/* Do faces (ia, pa) and (ib, pb) cross?  Disjoint faces: the Moller test.  Faces sharing one vertex
   s can still cross away from it, and then an opposite edge pierces the other face; skipping them
   (as this once did) missed crossings that MeshFix finds.  Faces sharing an edge cannot cross
   unless coplanar, which the flip tests own. */
int mesh_tri_pair(const int ia[3], const double *pa[3], const int ib[3], const double *pb[3]) {
	int n = 0, sa = 0, sb = 0;
	for (int p = 0; p < 3; p++) for (int q = 0; q < 3; q++) if (ia[p] == ib[q]) { n++; sa = p; sb = q; }
	if (n == 0) return mesh_tri_tri(pa[0], pa[1], pa[2], pb[0], pb[1], pb[2]);
	if (n > 1) return 0;
	const double *s = pa[sa], *a = pa[(sa + 1) % 3], *b = pa[(sa + 2) % 3], *c = pb[(sb + 1) % 3], *d = pb[(sb + 2) % 3];
	double e1[3], e2[3], na[3];
	mc_sub(a, s, e1); mc_sub(b, s, e2); mc_cross(e1, e2, na);
	return mesh_shared_cross(s, a, b, c, d, na);
}

int mesh_self_intersections(vec3i *tris, vec3d *pts, int ntri, int npt, uint8_t *hit) {
	int nself = 0;
	if (npt < 1) return 0;
	memset(hit, 0, (size_t)ntri);
	double lo[3] = { pts[0].x, pts[0].y, pts[0].z }, hi[3] = { lo[0], lo[1], lo[2] }, elen = 0.0, cell;
	for (int k = 0; k < 3; k++) if (!(fabs(lo[k]) <= DBL_MAX)) return -1;
	int g[3], *cnt = NULL, *cell_tri = NULL;
	float *tbox = NULL;
	int64_t ncell;
	for (int i = 1; i < npt; i++) {
		double p[3] = { pts[i].x, pts[i].y, pts[i].z };
		for (int k = 0; k < 3; k++) { if (!(fabs(p[k]) <= DBL_MAX)) return -1; lo[k] = MIN(lo[k], p[k]); hi[k] = MAX(hi[k], p[k]); }   /* NaN/Inf: no grid */
	}
	for (int t = 0; t < ntri; t++) elen += dx(pts[tris[t].x], pts[tris[t].y]);
	cell = ntri ? 2.0 * elen / ntri : 1.0;
	if (!(cell > 0.0)) cell = 1.0;
	for (int k = 0; k < 3; k++) { double c = (hi[k] - lo[k]) / 256 + 1e-9; if (c > cell) cell = c; }   /* <= 257^3 cells */
	double inv_cell = 1.0 / cell;
	for (int k = 0; k < 3; k++) g[k] = (int)((hi[k] - lo[k]) * inv_cell) + 1;
	ncell = (int64_t)g[0] * g[1] * g[2];
	cnt = (int *)calloc((size_t)ncell + 1, sizeof(int));
	tbox = (float *)malloc((size_t)ntri * 6 * sizeof(float));
	if (!cnt || !tbox) { free(cnt); free(tbox); return -1; }
	{
		int64_t total = 0;
		for (int t = 0; t < ntri; t++) {
			int v[3] = { tris[t].x, tris[t].y, tris[t].z }, c0[3], c1[3];
			const double *p0 = &pts[v[0]].x, *p1 = &pts[v[1]].x, *p2 = &pts[v[2]].x;
			float *bx = tbox + (size_t)t * 6;
			for (int k = 0; k < 3; k++) {
				double a = MIN(p0[k], MIN(p1[k], p2[k])), b = MAX(p0[k], MAX(p1[k], p2[k]));
				bx[k] = mesh_lo_f(a);
				bx[3 + k] = mesh_hi_f(b);
				c0[k] = mesh_clamp_cell((bx[k] - lo[k]) * inv_cell, g[k]);
				c1[k] = mesh_clamp_cell((bx[3 + k] - lo[k]) * inv_cell, g[k]);
			}
			total += (int64_t)(c1[0] - c0[0] + 1) * (c1[1] - c0[1] + 1) * (c1[2] - c0[2] + 1);
			if (total > MESH_GRID_MAX(int)) { free(tbox); free(cnt); return -1; }   /* only a hostile mesh: faces spanning the whole grid */
			for (int z = c0[2]; z <= c1[2]; z++) for (int y = c0[1]; y <= c1[1]; y++) for (int x = c0[0]; x <= c1[0]; x++)
				cnt[1 + x + g[0] * (y + (int64_t)g[1] * z)]++;
		}
		if (mesh_grid_crowded(cnt, ncell, ntri)) { free(tbox); free(cnt); return -1; }
		for (int64_t i = 0; i < ncell; i++) cnt[i + 1] += cnt[i];
		cell_tri = (int *)malloc((size_t)cnt[ncell] * sizeof(int));
		int *fill = (int *)calloc((size_t)ncell, sizeof(int));
		if (!cell_tri || !fill) { free(fill); free(tbox); free(cnt); free(cell_tri); return -1; }
		{
			for (int t = 0; t < ntri; t++) {
				int c0[3], c1[3];
				const float *bx = tbox + (size_t)t * 6;
				for (int k = 0; k < 3; k++) {
					c0[k] = mesh_clamp_cell((bx[k] - lo[k]) * inv_cell, g[k]);
					c1[k] = mesh_clamp_cell((bx[3 + k] - lo[k]) * inv_cell, g[k]);
				}
				for (int z = c0[2]; z <= c1[2]; z++) for (int y = c0[1]; y <= c1[1]; y++) for (int x = c0[0]; x <= c1[0]; x++) {
					int64_t c = x + g[0] * (y + (int64_t)g[1] * z);
					cell_tri[cnt[c] + fill[c]++] = t;
				}
			}
			/* -mesh -a runs nii2mesh per label inside its own parallel region; this one then
			   runs serially on the encountering thread (nested parallelism is inactive) */
			#ifdef _OPENMP
			#pragma omp parallel for schedule(dynamic, 4096)
			#endif
			for (int64_t c = 0; c < ncell; c++) {
				for (int i = cnt[c]; i < cnt[c + 1]; i++) {
					int a = cell_tri[i];
					const float *ba = tbox + (size_t)a * 6;
					int va[3] = { tris[a].x, tris[a].y, tris[a].z };
					const double *pa[3] = { &pts[va[0]].x, &pts[va[1]].x, &pts[va[2]].x };
					for (int j = i + 1; j < cnt[c + 1]; j++) {
						int b = cell_tri[j];
						const float *bb = tbox + (size_t)b * 6;
						if ((bb[3] < ba[0]) | (bb[0] > ba[3]) | (bb[4] < ba[1]) | (bb[1] > ba[4]) | (bb[5] < ba[2]) | (bb[2] > ba[5])) continue;
						int vb[3] = { tris[b].x, tris[b].y, tris[b].z };
						const double *pb[3] = { &pts[vb[0]].x, &pts[vb[1]].x, &pts[vb[2]].x };
						if (mesh_tri_pair(va, pa, vb, pb)) {
							#ifdef _OPENMP
							#pragma omp atomic write
							#endif
							hit[a] = 1;
							#ifdef _OPENMP
							#pragma omp atomic write
							#endif
							hit[b] = 1;
						}
					}
				}
			}
		}
		free(fill);
	}
	free(tbox); free(cnt); free(cell_tri);
	for (int t = 0; t < ntri; t++) nself += hit[t];
	return nself;
}

int mesh_report(vec3i *tris, vec3d *pts, int ntri, int npt, const char *label) {
	double t0 = clockMsec();
	size_t cap = 1;
	while (cap <= (size_t)ntri * 3) cap <<= 1;   /* at most 3*ntri edges (soup); always leaves empty slots */
	mc_edge *h = (mc_edge *)calloc(cap, sizeof(mc_edge));
	int *uf = (int *)malloc((size_t)npt * sizeof(int));
	int *deg = (int *)calloc((size_t)npt + 1, sizeof(int));
	int nedge = 0, nbound = 0, nnonman = 0, nnmv = 0, ncomp = 0, nloops = 0, nself;
	if (!h || !uf || !deg) { free(h); free(uf); free(deg); return 1; }
	for (int i = 0; i < npt; i++) uf[i] = i;
	for (int t = 0; t < ntri; t++) {
		int v[3] = { tris[t].x, tris[t].y, tris[t].z };
		for (int k = 0; k < 3; k++) {
			mc_edge *e = mc_efind(h, cap, mc_ekey(v[k], v[(k + 1) % 3]) + 1);   /* +1: 0 is empty */
			if (!e->key) { e->key = mc_ekey(v[k], v[(k + 1) % 3]) + 1; nedge++; }
			e->n++;
			mc_union(uf, v[k], v[(k + 1) % 3]);
			deg[v[k] + 1]++;
		}
	}
	for (size_t i = 0; i < cap; i++) if (h[i].key) { if (h[i].n == 1) nbound++; else if (h[i].n > 2) nnonman++; }
	for (int i = 0; i < npt; i++) if (deg[i + 1] && mc_find(uf, i) == i) ncomp++;
	/* boundary loops: union-find over boundary edges' endpoints, on a fresh forest.  Reported as
	   holes; two loops touching at one vertex count once (that vertex is also non-manifold). */
	for (int i = 0; i < npt; i++) uf[i] = i;
	for (size_t i = 0; i < cap; i++) if (h[i].key && h[i].n == 1) {
		uint64_t k = h[i].key - 1;
		mc_union(uf, (int)(k >> 32), (int)(uint32_t)k);
	}
	{	uint8_t *onb = (uint8_t *)calloc((size_t)npt, 1);
		if (onb) {
			for (size_t i = 0; i < cap; i++) if (h[i].key && h[i].n == 1) {
				uint64_t k = h[i].key - 1; onb[k >> 32] = 1; onb[(uint32_t)k] = 1; }
			for (int i = 0; i < npt; i++) if (onb[i] && mc_find(uf, i) == i) nloops++;
			free(onb);
		}
	}
	free(h);   /* release edge hash before vertex-fan CSR and self-intersection grid to curb peak RSS */
	int *vt = (int *)malloc((size_t)ntri * 3 * sizeof(int));   /* vertex -> incident triangles, CSR */
	if (!vt) { free(uf); free(deg); return 1; }
	/* non-manifold vertices: the incident triangles must form ONE fan joined by edges through v.
	   Faces sharing a neighbour u of v share the edge (v,u): `first` remembers the first such face
	   per u (valid while stamp[u] == v), so a fan costs O(valence), not O(valence^2) */
	for (int i = 0; i < npt; i++) deg[i + 1] += deg[i];
	{	int *fill = (int *)mesh_calloc(npt, sizeof(int)), *stamp = (int *)mesh_malloc(npt, sizeof(int)), *first = (int *)mesh_malloc(npt, sizeof(int));
		for (int i = 0; i < npt; i++) stamp[i] = -1;
		for (int t = 0; t < ntri; t++) {
			int v[3] = { tris[t].x, tris[t].y, tris[t].z };
			for (int k = 0; k < 3; k++) vt[deg[v[k]] + fill[v[k]]++] = t;
		}
		for (int v = 0; v < npt; v++) {
			int n = deg[v + 1] - deg[v], *tv = vt + deg[v], comps = n;
			if (n < 2 || n > npt) continue;   /* uf is the scratch forest; n > npt only on duplicate-face garbage */
			for (int a = 0; a < n; a++) uf[a] = a;   /* uf reused as a tiny local forest */
			for (int a = 0; a < n; a++) {
				int va[3] = { tris[tv[a]].x, tris[tv[a]].y, tris[tv[a]].z };
				for (int p = 0; p < 3; p++) {
					int u = va[p];
					if (u == v) continue;
					if (stamp[u] != v) { stamp[u] = v; first[u] = a; continue; }
					int ra = mc_find(uf, a), rb = mc_find(uf, first[u]);
					if (ra != rb) { uf[ra] = rb; comps--; }
				}
			}
			if (comps > 1) nnmv++;
		}
		free(fill); free(stamp); free(first);
	}
	free(uf); free(deg); free(vt);
	uint8_t *hit = (uint8_t *)calloc((size_t)ntri, 1);
	nself = hit ? mesh_self_intersections(tris, pts, ntri, npt, hit) : -1;
	free(hit);
	{	int euler = npt - nedge + ntri;
		int genus2 = 2 * ncomp - nloops - euler;   /* 2G, from V - E + F = 2C - 2G - B */
		char self[16] = "n/a", genus[16] = "n/a";   /* self: the grid did not fit; genus: only meaningful on a manifold */
		if (nself >= 0) snprintf(self, sizeof self, "%d", nself);
		if (!nnonman && !nnmv) snprintf(genus, sizeof genus, "%g", genus2 / 2.0);
		printf("%s: V=%d E=%d F=%d components=%d euler=%d genus=%s boundary_edges=%d holes=%d nonmanifold_edges=%d nonmanifold_vertices=%d self_intersecting=%s (%ld ms)\n",
			label, npt, nedge, ntri, ncomp, euler, genus, nbound, nloops, nnonman, nnmv, self, timediff(t0, clockMsec()));
	}
	return 0;
}

static bool littleEndianPlatform() {
	uint32_t value = 1;
	return (*((char *)&value) == 1);
}

static void swap_4bytes(size_t n, void *ar) { // 4 bytes at a time
	size_t ii;
	unsigned char *cp0 = (unsigned char *)ar, *cp1, *cp2;
	unsigned char tval;
	for (ii = 0; ii < n; ii++) {
		cp1 = cp0;
		cp2 = cp0 + 3;
		tval = *cp1;
		*cp1 = *cp2;
		*cp2 = tval;
		cp1++;
		cp2--;
		tval = *cp1;
		*cp1 = *cp2;
		*cp2 = tval;
		cp0 += 4;
	}
	return;
}

/* EXIT_FAILURE if any write, or the close, failed (e.g. disk full) */
static int fclose_status(FILE *fp) {
	int err = ferror(fp);
	return (fclose(fp) || err) ? EXIT_FAILURE : EXIT_SUCCESS;
}

#ifdef HAVE_ZLIB
#ifdef HAVE_JSON

enum TZipMethod { zmZlib,
				  zmGzip,
				  zmBase64,
				  zmLzip,
				  zmLzma,
				  zmLz4,
				  zmLz4hc };

static int zmat_run(const size_t inputsize, unsigned char *inputstr, size_t *outputsize, unsigned char **outputbuf, const int zipid, int *ret, const int iscompress) {
	z_stream zs;
	size_t buflen[2] = {0};
	*outputbuf = NULL;
	zs.zalloc = Z_NULL;
	zs.zfree = Z_NULL;
	zs.opaque = Z_NULL;
	if (inputsize == 0 || inputsize > UINT_MAX)   /* zlib's avail_in is a 32-bit uInt: larger would be truncated */
		return -1;
	if (iscompress) {
		/** perform compression or encoding   */
		if (zipid == zmBase64) {
			/** base64 encoding  */
			*outputbuf = base64_encode((const unsigned char *)inputstr, inputsize, outputsize);
		} else if (zipid == zmZlib) {
			/** zlib (.zip) or gzip (.gz) compression  */
			if (deflateInit(&zs, (iscompress > 0) ? Z_DEFAULT_COMPRESSION : (-iscompress)) != Z_OK)
				return -2;
			uLong bound = deflateBound(&zs, (uLong)inputsize);
			if (bound > UINT_MAX) { deflateEnd(&zs); return -1; }
			buflen[0] = (size_t)bound;
			*outputbuf = (unsigned char *)malloc(buflen[0]);
			if (!*outputbuf) { deflateEnd(&zs); return -1; }
			zs.avail_in = (uInt)inputsize;		 /* size of input, string + terminator*/
			zs.next_in = (Bytef *)inputstr;		 /* input char array*/
			zs.avail_out = (uInt)bound;			 /* size of output*/
			zs.next_out = (Bytef *)(*outputbuf); /*(Bytef *)(); // output char array*/
			*ret = deflate(&zs, Z_FINISH);
			*outputsize = zs.total_out;
			deflateEnd(&zs);
			if (*ret != Z_STREAM_END) {
				free(*outputbuf);
				*outputbuf = NULL;
				return -3;
			}
		} else {
			return -7;
		}
	} else {
		/** perform decompression or decoding */
		if (zipid == zmBase64) {
			/** base64 decoding  */
			*outputbuf = base64_decode((const unsigned char *)inputstr, inputsize, outputsize);
		} else if (zipid == zmZlib) {
			/** zlib (.zip) or gzip (.gz) decompression */
			int count = 1;
			if (zipid == zmZlib)
				if (inflateInit(&zs) != Z_OK)
					return -2;
			buflen[0] = inputsize * 20;
			*outputbuf = (unsigned char *)malloc(buflen[0]);
			if (!*outputbuf) { inflateEnd(&zs); return -1; }
			zs.avail_in = inputsize;			 /* size of input, string + terminator*/
			zs.next_in = inputstr;				 /* input char array*/
			zs.avail_out = buflen[0];			 /* size of output*/
			zs.next_out = (Bytef *)(*outputbuf); /*(Bytef *)(); // output char array*/
			while ((*ret = inflate(&zs, Z_SYNC_FLUSH)) != Z_STREAM_END && count <= 10) {
				unsigned char *tmp = (unsigned char *)realloc(*outputbuf, (buflen[0] << count));
				if (!tmp) { free(*outputbuf); *outputbuf = NULL; inflateEnd(&zs); return -1; }
				*outputbuf = tmp;
				zs.next_out = (Bytef *)(*outputbuf + (buflen[0] << (count - 1)));
				zs.avail_out = (buflen[0] << (count - 1)); /* size of output*/
				count++;
			}
			*outputsize = zs.total_out;

			if (*ret != Z_STREAM_END && *ret != Z_OK)
				return -3;
			inflateEnd(&zs);
		} else {
			return -7;
		}
	}
	return 0;
}

/* one JMesh array: zlib then base64 */
static int jmsh_array(cJSON *root, const char *name, const char *type, int n, const void *data, size_t bytes) {
	cJSON *node = cJSON_CreateObject();
	int dim[2] = {n, 3}, len[2] = {1, n * 3}, status = 0;
	size_t zbytes, b64bytes;
	unsigned char *zipped = NULL, *b64 = NULL;
	cJSON_AddItemToObject(root, name, node);
	cJSON_AddStringToObject(node, "_ArrayType_", type);
	cJSON_AddItemToObject(node, "_ArraySize_", cJSON_CreateIntArray(dim, 2));
	cJSON_AddStringToObject(node, "_ArrayZipType_", "zlib");
	cJSON_AddItemToObject(node, "_ArrayZipSize_", cJSON_CreateIntArray(len, 2));
	int ret = zmat_run(bytes, (unsigned char *)data, &zbytes, &zipped, zmZlib, &status, 1);
	if (!ret)
		ret = zmat_run(zbytes, zipped, &b64bytes, &b64, zmBase64, &status, 1);
	if (!ret && b64)
		cJSON_AddStringToObject(node, "_ArrayZipData_", (char *)b64);
	free(zipped);
	free(b64);
	return (!ret && b64) ? EXIT_SUCCESS : EXIT_FAILURE;
}

static int save_jmsh(const char *fnm, vec3i *tris, vec3d *pts, int ntri, int npt) {
	cJSON *root = cJSON_CreateObject(), *hdr = cJSON_CreateObject();
	cJSON_AddItemToObject(root, "_DataInfo_", hdr);
	cJSON_AddStringToObject(hdr, "JMeshVersion", "0.5");
	cJSON_AddStringToObject(hdr, "Comment", "Created by nii2mesh");
	uint32_t *face = (uint32_t *)mesh_malloc((size_t)ntri * 3, sizeof(uint32_t));
	memcpy(face, tris, (size_t)ntri * sizeof(vec3i));
	for (size_t i = 0; i < (size_t)ntri * 3; i++)
		face[i]++; // JMesh indices are 1-based
	int ret = jmsh_array(root, "MeshVertex3", "double", npt, pts, (size_t)npt * sizeof(vec3d));
	if (ret == EXIT_SUCCESS)
		ret = jmsh_array(root, "MeshTri3", "uint32", ntri, face, (size_t)ntri * sizeof(vec3i));
	free(face);
	char *jsonstr = (ret == EXIT_SUCCESS) ? cJSON_Print(root) : NULL;
	cJSON_Delete(root);
	if (!jsonstr)
		return EXIT_FAILURE;
	FILE *fp = fopen(fnm, "wt");
	if (fp)
		fprintf(fp, "%s\n", jsonstr);
	free(jsonstr);
	return fp ? fclose_status(fp) : EXIT_FAILURE;
}
#endif // HAVE_JSON
#endif // HAVE_ZLIB

typedef struct {
	float x, y, z;
} vec3s; // single precision (float32)

static vec3s vec3d2vec4s(vec3d v) {
	return (vec3s){.x = (float)v.x, .y = (float)v.y, .z = (float)v.z};
} // convert float64 to float32

/* MZ3 header https://github.com/neurolabusc/surf-ice/tree/master/mz3 */
#ifdef _MSC_VER
#pragma pack(2)
struct mz3hdr {
	uint16_t SIGNATURE, ATTR;
	uint32_t NFACE, NVERT, NSKIP;
};
#pragma pack()
#else
struct __attribute__((__packed__)) mz3hdr {
	uint16_t SIGNATURE, ATTR;
	uint32_t NFACE, NVERT, NSKIP;
};
#endif
#define MZ3_SIGNATURE 0x5A4D

#ifdef HAVE_ZLIB
static bool gz_write_all(gzFile f, const void *buf, size_t n) {
	for (const char *p = (const char *)buf; n;) { // gzwrite takes an unsigned and fails above INT_MAX
		unsigned c = (n > (1u << 30)) ? (1u << 30) : (unsigned)n;
		if (gzwrite(f, p, c) != (int)c)
			return false;
		p += c;
		n -= c;
	}
	return true;
}
#endif

static int save_mz3(const char *fnm, vec3i *tris, vec3d *pts, int ntri, int npt, bool isGz) {
	struct mz3hdr h = {MZ3_SIGNATURE, 3, (uint32_t)ntri, (uint32_t)npt, 0}; // ATTR: isFACE +1 isVERT +2
	bool swap = !littleEndianPlatform();
	size_t tbytes = (size_t)ntri * sizeof(vec3i), vbytes = (size_t)npt * sizeof(vec3s);
	vec3i *t = tris;
	vec3s *pts32 = (vec3s *)mesh_malloc(npt, sizeof(vec3s));
	for (int i = 0; i < npt; i++) // double->single precision
		pts32[i] = vec3d2vec4s(pts[i]);
	if (swap) {
		swap_4bytes(3, &h.NFACE);
		t = (vec3i *)mesh_malloc(ntri, sizeof(vec3i));
		memcpy(t, tris, tbytes);
		swap_4bytes((size_t)ntri * 3, t);
		swap_4bytes((size_t)npt * 3, pts32);
	}
	int ret = EXIT_FAILURE;
#ifdef HAVE_ZLIB
	if (isGz) {
		gzFile fgz = gzopen(fnm, "w");
		if (fgz) {
			bool ok = gz_write_all(fgz, &h, sizeof(h)) && gz_write_all(fgz, t, tbytes) && gz_write_all(fgz, pts32, vbytes);
			ret = (gzclose(fgz) == Z_OK && ok) ? EXIT_SUCCESS : EXIT_FAILURE;
		}
	} else
#endif
	{
		FILE *fp = fopen(fnm, "wb");
		if (fp) {
			fwrite(&h, sizeof(h), 1, fp);
			fwrite(t, 1, tbytes, fp);
			fwrite(pts32, 1, vbytes, fp);
			ret = fclose_status(fp);
		}
	}
	if (t != tris)
		free(t);
	free(pts32);
	return ret;
}

#ifdef HAVE_FORMATS

static int save_freesurfer(const char *fnm, vec3i *tris, vec3d *pts, int ntri, int npt) {
	// FreeSurfer Triangle Surface Binary Format http://www.grahamwideman.com/gw/brain/fs/surfacefileformats.htm
	uint8_t magic[3] = {0xFF, 0xFF, 0xFE};
	FILE *fp = fopen(fnm, "wb");
	if (fp == NULL)
		return EXIT_FAILURE;
	fwrite(magic, 3, 1, fp);
	time_t t = time(NULL);
	char s[128] = "";
	struct tm *tm = localtime(&t);
	strftime(s, sizeof(s), "created by niimath on %c\n\n", tm);
	fwrite(s, strlen(s), 1, fp);
	int32_t VertexCount = npt;
	int32_t FaceCount = ntri;
	if (littleEndianPlatform()) {
		swap_4bytes(1, &VertexCount);
		swap_4bytes(1, &FaceCount);
	}
	fwrite(&VertexCount, sizeof(int32_t), 1, fp);
	fwrite(&FaceCount, sizeof(int32_t), 1, fp);
	vec3s *pts32 = (vec3s *)mesh_malloc(npt, sizeof(vec3s));
	for (int i = 0; i < npt; i++) // double->single precision
		pts32[i] = vec3d2vec4s(pts[i]);
	if (littleEndianPlatform())
		swap_4bytes(npt * 3, pts32);
	fwrite(pts32, npt * sizeof(vec3s), 1, fp);
	free(pts32);
	if (littleEndianPlatform()) {
		vec3i *trisSwap = (vec3i *)mesh_malloc(ntri, sizeof(vec3i));
		for (int i = 0; i < ntri; i++)
			trisSwap[i] = tris[i];
		swap_4bytes(ntri * 3, trisSwap);
		fwrite(trisSwap, ntri * sizeof(vec3i), 1, fp);
		free(trisSwap);
	} else
		fwrite(tris, ntri * sizeof(vec3i), 1, fp);
	return fclose_status(fp);
}

static int save_json(const char *fnm, vec3i *tris, vec3d *pts, int ntri, int npt) {
	FILE *fp = fopen(fnm, "w");
	if (fp == NULL)
		return EXIT_FAILURE;
	fprintf(fp, "{\n");
	fprintf(fp, "\t\"_DataInfo_\":{\n\t\t\"JMeshVersion\":\"0.5\",\n\t\t\"Comment\":\"Created by nii2mesh\"\n\t},\n");
	fprintf(fp, "\t\"MeshVertex3\":[\n");
	for (int i = 0; i < npt; i++)
		fprintf(fp, "[%g,\t%g,\t%g]%s\n", pts[i].x, pts[i].y, pts[i].z, (i + 1 < npt) ? "," : "");
	fprintf(fp, "\t],\n\t\"MeshTri3\":[\n");
	for (int i = 0; i < ntri; i++)
		fprintf(fp, "[%d,\t%d,\t%d]%s\n", tris[i].x + 1, tris[i].y + 1, tris[i].z + 1, (i + 1 < ntri) ? "," : "");
	fprintf(fp, "\t]\n}\n");
	return fclose_status(fp);
}

static int save_off(const char *fnm, vec3i *tris, vec3d *pts, int ntri, int npt) {
	FILE *fp = fopen(fnm, "w");
	if (fp == NULL)
		return EXIT_FAILURE;
	fprintf(fp, "OFF\n%d\t%d\t0\n", npt, ntri);
	for (int i = 0; i < npt; i++)
		fprintf(fp, "%g %g %g\n", pts[i].x, pts[i].y, pts[i].z);
	for (int i = 0; i < ntri; i++)
		fprintf(fp, "3 %d %d %d\n", tris[i].x, tris[i].y, tris[i].z);
	return fclose_status(fp);
}

static int save_obj(const char *fnm, vec3i *tris, vec3d *pts, int ntri, int npt) {
	FILE *fp = fopen(fnm, "w");
	if (fp == NULL)
		return EXIT_FAILURE;
	for (int i = 0; i < npt; i++)
		fprintf(fp, "v %g %g %g\n", pts[i].x, pts[i].y, pts[i].z);
	for (int i = 0; i < ntri; i++)
		fprintf(fp, "f %d %d %d\n", tris[i].x + 1, tris[i].y + 1, tris[i].z + 1);
	return fclose_status(fp);
}

static int save_stl(const char *fnm, vec3i *tris, vec3d *pts, int ntri, int npt) {
// binary STL http://paulbourke.net/dataformats/stl/
// n.b. like other tools, ignores formal restriction that all adjacent facets must share two common vertices.
// n.b. does not write normal
#ifdef _MSC_VER
#pragma pack(2)
	typedef struct {
		vec3s norm, pts[3];
		uint16_t spacer;
	} tfacet;
#pragma pack()
#else
	typedef struct __attribute__((__packed__)) {
		vec3s norm, pts[3];
		uint16_t spacer;
	} tfacet;
#endif
	FILE *fp = fopen(fnm, "wb");
	if (fp == NULL)
		return EXIT_FAILURE;
	uint8_t hdr[80] = {0};
	fwrite(hdr, 80, 1, fp);
	int32_t nf = ntri;
	fwrite(&nf, sizeof(int32_t), 1, fp);
	tfacet *facets = (tfacet *)mesh_malloc(ntri, sizeof(tfacet));
	vec3s n0 = (vec3s){.x = 0.0, .y = 0.0, .z = 0.0};
	for (int i = 0; i < ntri; i++) { // double->single precision
		facets[i].norm = n0;
		facets[i].pts[0] = vec3d2vec4s(pts[tris[i].x]);
		facets[i].pts[1] = vec3d2vec4s(pts[tris[i].y]);
		facets[i].pts[2] = vec3d2vec4s(pts[tris[i].z]);
		facets[i].spacer = 0;
	}
	fwrite(facets, ntri * sizeof(tfacet), 1, fp);
	free(facets);
	return fclose_status(fp);
}

static int save_ply(const char *fnm, vec3i *tris, vec3d *pts, int ntri, int npt) {
#ifdef _MSC_VER
#pragma pack(1)
	typedef struct {
		uint8_t n;
		int32_t x, y, z;
	} vec1b3i;
#pragma pack()
#else
	typedef struct __attribute__((__packed__)) {
		uint8_t n;
		int32_t x, y, z;
	} vec1b3i;
#endif
	FILE *fp = fopen(fnm, "wb");
	if (fp == NULL)
		return EXIT_FAILURE;
	fputs("ply\n", fp);
	if (littleEndianPlatform())
		fputs("format binary_little_endian 1.0\n", fp);
	else
		fputs("format binary_big_endian 1.0\n", fp);
	fputs("comment niimath\n", fp);
	char vpts[80];
	sprintf(vpts, "element vertex %d\n", npt);
	fwrite(vpts, strlen(vpts), 1, fp);
	fputs("property float x\n", fp);
	fputs("property float y\n", fp);
	fputs("property float z\n", fp);
	char vfc[80];
	sprintf(vfc, "element face %d\n", ntri);
	fwrite(vfc, strlen(vfc), 1, fp);
	fputs("property list uchar int vertex_indices\n", fp);
	fputs("end_header\n", fp);
	vec3s *pts32 = (vec3s *)mesh_malloc(npt, sizeof(vec3s));
	for (int i = 0; i < npt; i++) { // double->single precision
		pts32[i].x = pts[i].x;
		pts32[i].y = pts[i].y;
		pts32[i].z = pts[i].z;
	}
	fwrite(pts32, npt * sizeof(vec3s), 1, fp);
	free(pts32);
	vec1b3i *tris4 = (vec1b3i *)mesh_malloc(ntri, sizeof(vec1b3i));
	for (int i = 0; i < ntri; i++) { // double->single precision
		tris4[i].n = 3;
		tris4[i].x = tris[i].x;
		tris4[i].y = tris[i].y;
		tris4[i].z = tris[i].z;
	}
	fwrite(tris4, ntri * sizeof(vec1b3i), 1, fp);
	free(tris4);
	return fclose_status(fp);
}

/* one GIfTI <Data> payload: (optionally zlib) then base64 */
static int gii_data(FILE *fp, const void *data, size_t bytes, bool isGz) {
	size_t out_len;
	unsigned char *enc;
#ifdef HAVE_ZLIB
	if (isGz) {
		uLongf destLen = compressBound(bytes);
		unsigned char *ostream = (unsigned char *)mesh_malloc(destLen, 1);
		enc = (compress(ostream, &destLen, (const unsigned char *)data, bytes) == Z_OK) ? base64_encode(ostream, destLen, &out_len) : NULL;
		free(ostream);
	} else
#endif
		enc = base64_encode((const unsigned char *)data, bytes, &out_len);
	if (!enc)
		return EXIT_FAILURE;
	fputs("      <Data>", fp);
	fwrite(enc, out_len, 1, fp);
	fputs("</Data>\n", fp);
	free(enc);
	return EXIT_SUCCESS;
}

static void gii_array_header(FILE *fp, const char *type, int n, bool isGz, const char *intent) {
	fprintf(fp, "   <DataArray  ArrayIndexingOrder=\"RowMajorOrder\"\n"
		"               DataType=\"%s\"\n"
		"               Dim0=\"%d\"\n"
		"               Dim1=\"3\"\n"
		"               Dimensionality=\"2\"\n"
		"               Encoding=\"%s\"\n"
		"               Endian=\"%s\"\n"
		"               ExternalFileName=\"\"\n"
		"               ExternalFileOffset=\"\"\n"
		"               Intent=\"%s\">\n"
		"      <MetaData>\n"
		"      </MetaData>\n",
		type, n, isGz ? "GZipBase64Binary" : "Base64Binary", littleEndianPlatform() ? "LittleEndian" : "BigEndian", intent);
}

static int save_gii(const char *fnm, vec3i *tris, vec3d *pts, int ntri, int npt, bool isGz) {
	// https://www.nitrc.org/projects/gifti/
#ifndef HAVE_ZLIB
	isGz = false;
#endif
	FILE *fp = fopen(fnm, "wb");
	if (fp == NULL)
		return EXIT_FAILURE;
	fputs("<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n"
		"<!DOCTYPE GIFTI SYSTEM \"http://www.nitrc.org/frs/download.php/115/gifti.dtd\">\n"
		"<GIFTI Version=\"1.0\"  NumberOfDataArrays=\"2\">\n"
		"   <MetaData>\n"
		"      <MD>\n"
		"          <Name><![CDATA[nii2mesh-version]]></Name>\n"
		"          <Value><![CDATA[nii2mesh, 1 Jan 2022]]></Value>\n"
		"      </MD>\n"
		"   </MetaData>\n"
		"   <LabelTable/>\n", fp);
	gii_array_header(fp, "NIFTI_TYPE_INT32", ntri, isGz, "NIFTI_INTENT_TRIANGLE");
	int ret = gii_data(fp, tris, (size_t)ntri * sizeof(vec3i), isGz);
	fputs("   </DataArray>\n", fp);
	gii_array_header(fp, "NIFTI_TYPE_FLOAT32", npt, isGz, "NIFTI_INTENT_POINTSET");
	fputs("      <CoordinateSystemTransformMatrix>\n"
		"         <DataSpace><![CDATA[NIFTI_XFORM_UNKNOWN]]></DataSpace>\n"
		"         <TransformedSpace><![CDATA[NIFTI_XFORM_UNKNOWN]]></TransformedSpace>\n"
		"         <MatrixData>1.000000 0.000000 0.000000 0.000000 0.000000 1.000000 0.000000 0.000000 0.000000 0.000000 1.000000 0.000000 0.000000 0.000000 0.000000 1.000000 </MatrixData>\n"
		"      </CoordinateSystemTransformMatrix>\n", fp);
	vec3s *pts32 = (vec3s *)mesh_malloc(npt, sizeof(vec3s));
	for (int i = 0; i < npt; i++) // double->single precision
		pts32[i] = vec3d2vec4s(pts[i]);
	if (ret == EXIT_SUCCESS)
		ret = gii_data(fp, pts32, (size_t)npt * sizeof(vec3s), isGz);
	free(pts32);
	fputs("   </DataArray>\n"
		"</GIFTI>\n", fp);
	return (fclose_status(fp) == EXIT_SUCCESS) ? ret : EXIT_FAILURE;
}

static int save_vtk(const char *fnm, vec3i *tris, vec3d *pts, int ntri, int npt) {
	typedef struct {
		uint32_t n, x, y, z;
	} vec4i;
	FILE *fp = fopen(fnm, "wb");
	if (fp == NULL)
		return EXIT_FAILURE;
	fputs("# vtk DataFile Version 3.0\n", fp);
	fputs("this file was written using niimath\n", fp);
	fputs("BINARY\n", fp);
	fputs("DATASET POLYDATA\n", fp);
	char vpts[80];
	sprintf(vpts, "POINTS %d float\n", npt);
	fwrite(vpts, strlen(vpts), 1, fp);
	vec3s *pts32 = (vec3s *)mesh_malloc(npt, sizeof(vec3s));
	for (int i = 0; i < npt; i++) // double->single precision
		pts32[i] = vec3d2vec4s(pts[i]);
	if (littleEndianPlatform())
		swap_4bytes(3 * npt, pts32);
	fwrite(pts32, npt * sizeof(vec3s), 1, fp);
	free(pts32);
	char vfac[80];
	sprintf(vfac, "POLYGONS %d %d\n", ntri, ntri * 4);
	fwrite(vfac, strlen(vfac), 1, fp);
	vec4i *tris4 = (vec4i *)mesh_malloc(ntri, sizeof(vec4i));
	for (int i = 0; i < ntri; i++) { // double->single precision
		tris4[i].n = 3;
		tris4[i].x = tris[i].x;
		tris4[i].y = tris[i].y;
		tris4[i].z = tris[i].z;
	}
	if (littleEndianPlatform())
		swap_4bytes(4 * ntri, tris4);
	fwrite(tris4, ntri * sizeof(vec4i), 1, fp);
	free(tris4);
	return fclose_status(fp);
}

#endif // HAVE_FORMATS

void strip_ext(char *fname) {
	char *end = fname + strlen(fname);
	while (end > fname && *end != '.' && *end != '\\' && *end != '/') {
		--end;
	}
	if ((end > fname && *end == '.') &&
		(*(end - 1) != '\\' && *(end - 1) != '/')) {
		*end = '\0';
	}
}

int save_mesh(const char *fnm, vec3i *tris, vec3d *pts, int ntri, int npt, bool isGz) {
	char basenm[768], ext[768] = "";
	size_t fnmlen = strlen(fnm);
	if (fnmlen >= sizeof(basenm) - 5) {
		fprintf(stderr, "** filename too long (max %d chars): %s\n", (int)(sizeof(basenm) - 6), fnm);
		return EXIT_FAILURE;
	}
	strncpy(basenm, fnm, sizeof(basenm) - 1);
	basenm[sizeof(basenm) - 1] = '\0';
	strip_ext(basenm); // ~/file.nii -> ~/file
	if (fnmlen > strlen(basenm))
		strncpy(ext, fnm + strlen(basenm), sizeof(ext) - 1);
	ext[sizeof(ext) - 1] = '\0';
	if (strstr(ext, ".mz3"))
		return save_mz3(fnm, tris, pts, ntri, npt, isGz);
#ifdef HAVE_FORMATS
	else if (strstr(ext, ".gii"))
		return save_gii(fnm, tris, pts, ntri, npt, isGz);
	else if ((strstr(ext, ".inflated")) || (strstr(ext, ".pial")))
		return save_freesurfer(fnm, tris, pts, ntri, npt);
	else if (strstr(ext, ".json"))
		return save_json(fnm, tris, pts, ntri, npt);
	else if (strstr(ext, ".off"))
		return save_off(fnm, tris, pts, ntri, npt);
	else if (strstr(ext, ".obj"))
		return save_obj(fnm, tris, pts, ntri, npt);
	else if (strstr(ext, ".ply"))
		return save_ply(fnm, tris, pts, ntri, npt);
	else if (strstr(ext, ".stl"))
		return save_stl(fnm, tris, pts, ntri, npt);
	else if (strstr(ext, ".vtk"))
		return save_vtk(fnm, tris, pts, ntri, npt);
#endif // HAVE_FORMATS
#ifdef HAVE_ZLIB
#ifdef HAVE_JSON
	else if (strstr(ext, ".jmsh"))
		return save_jmsh(fnm, tris, pts, ntri, npt);
#endif // HAVE_JSON
#endif // HAVE_ZLIB
	snprintf(basenm, sizeof(basenm), "%s.mz3", fnm);
	return save_mz3(basenm, tris, pts, ntri, npt, isGz);
}

static double sform(vec3d p, const float srow[4]) {
	return (p.x * srow[0]) + (p.y * srow[1]) + (p.z * srow[2]) + srow[3];
}

void apply_sform(vec3i *t, vec3d *p, int nt, int np, const float sto[3][4]) {
	for (int i = 0; i < np; i++) {
		vec3d v = p[i];
		p[i].x = sform(v, sto[0]);
		p[i].y = sform(v, sto[1]);
		p[i].z = sform(v, sto[2]);
	}
	float det = sto[0][0] * (sto[1][1] * sto[2][2] - sto[1][2] * sto[2][1])
		- sto[0][1] * (sto[1][0] * sto[2][2] - sto[1][2] * sto[2][0])
		+ sto[0][2] * (sto[1][0] * sto[2][1] - sto[1][1] * sto[2][0]);
	if (det >= 0.0)
		return; // positive volume
	// negative volume: we need to reverse the triangle winding
	for (int i = 0; i < nt; i++) {
		vec3i f = t[i];
		t[i].x = f.y;
		t[i].y = f.x;
	}
}

bool isMz3(const char *fnm) { // last extension is .mz3
	const char *ext = strrchr(fnm, '.');
	return ext && strncmp(ext, ".mz3", 4) == 0 && !strpbrk(ext, "/\\");
}

/* ---- MZ3 reader: a trust boundary.  Counts are capped (MESH_MAX_COUNT) so no size or int
   product downstream can wrap, reads must be complete, and every face index must name a vertex. */
#ifdef HAVE_ZLIB
typedef gzFile mz3file;
static mz3file mz3_open(const char *fnm) { return gzopen(fnm, "rb"); } // gzread passes uncompressed files through
static bool mz3_close(mz3file f) { return gzclose(f) == Z_OK; } // a truncated gzip trailer surfaces only here
static bool mz3_read(mz3file f, void *buf, size_t n) {
	for (char *p = (char *)buf; n;) { // gzread takes an unsigned and fails above INT_MAX
		unsigned c = (n > (1u << 30)) ? (1u << 30) : (unsigned)n;
		if (gzread(f, p, c) != (int)c)
			return false;
		p += c;
		n -= c;
	}
	return true;
}
#else
typedef FILE *mz3file;
static mz3file mz3_open(const char *fnm) { return fopen(fnm, "rb"); }
static bool mz3_close(mz3file f) { return fclose(f) == 0; }
static bool mz3_read(mz3file f, void *buf, size_t n) { return fread(buf, 1, n, f) == n; }
#endif

static bool mz3_skip(mz3file f, uint32_t n) {
	char buf[4096];
	while (n) {
		size_t c = (n < sizeof(buf)) ? n : sizeof(buf);
		if (!mz3_read(f, buf, c))
			return false;
		n -= (uint32_t)c;
	}
	return true;
}

int read_mz3(const char *fnm, vec3d **verts, vec3i **tris, int *nvert, int *ntri) {
	struct mz3hdr h;
	mz3file f = mz3_open(fnm);
	if (!f) {
		fprintf(stderr, "Unable to open mz3 %s\n", fnm);
		return EXIT_FAILURE;
	}
	if (!mz3_read(f, &h, sizeof(h)) || h.SIGNATURE != MZ3_SIGNATURE || h.NFACE < 1 || h.NVERT < 3 || h.NFACE > MESH_MAX_COUNT || h.NVERT > MESH_MAX_COUNT || !mz3_skip(f, h.NSKIP)) {
		mz3_close(f);
		fprintf(stderr, "Not an mz3 mesh with 1..%d faces and 3..%d vertices: %s\n", MESH_MAX_COUNT, MESH_MAX_COUNT, fnm);
		return EXIT_FAILURE;
	}
	vec3i *t = (vec3i *)mesh_malloc(h.NFACE, sizeof(vec3i));
	vec3s *v32 = (vec3s *)mesh_malloc(h.NVERT, sizeof(vec3s));
	bool ok = mz3_read(f, t, (size_t)h.NFACE * sizeof(vec3i)) && mz3_read(f, v32, (size_t)h.NVERT * sizeof(vec3s));
	ok = mz3_close(f) && ok;
	for (uint32_t i = 0; ok && i < h.NFACE; i++)
		ok = (uint32_t)t[i].x < h.NVERT && (uint32_t)t[i].y < h.NVERT && (uint32_t)t[i].z < h.NVERT;
	if (!ok) {
		free(t);
		free(v32);
		fprintf(stderr, "Truncated mz3, or a face names a vertex outside 0..%u: %s\n", h.NVERT - 1, fnm);
		return EXIT_FAILURE;
	}
	vec3d *v = (vec3d *)mesh_malloc(h.NVERT, sizeof(vec3d));
	for (uint32_t i = 0; i < h.NVERT; i++)
		v[i] = (vec3d){v32[i].x, v32[i].y, v32[i].z};
	free(v32);
	*verts = v;
	*tris = t;
	*nvert = (int)h.NVERT;
	*ntri = (int)h.NFACE;
	return EXIT_SUCCESS;
}

/* ---- the pipelines shared by niimath (-mesh, .mz3 input) and nii2mesh ---- */

/* Default isolevels for -i d/m/b: 4-class Otsu (Liao 2001) on a 256-bin histogram of the robust
   range (2nd..98th percentile, FSL's 1001-bin rule).  The arithmetic is niimath's float path
   (otsu_thresholds mode 5 + nifti_robust_range) verbatim, so both tools pick the same levels. */
static void mesh_robust_range(const float *img, int nvox, float *pct2, float *pct98) {
	float mn = INFINITY, mx = -INFINITY;
	size_t nZero = 0, nExcluded = 0;
	for (int i = 0; i < nvox; i++) {
		if (!(img[i] >= -DBL_MAX && img[i] <= DBL_MAX)) { nExcluded++; continue; }   /* finite, even under -ffast-math */
		if (img[i] == 0.0) nZero++;
		mn = fmin(img[i], mn);
		mx = fmax(img[i], mx);
	}
	if ((nZero > 0) && (mn > 0.0)) mn = 0.0;
	*pct2 = mn;
	*pct98 = mx;
	size_t nIncluded = (size_t)nvox - nExcluded, n2pct = round(nIncluded * 0.02);
	float span = mx - mn;
	if (!(mn < mx) || n2pct < 1 || nIncluded < 100 || !(span <= DBL_MAX)) return;
	enum { nBins = 1001 };
	float scl = (nBins - 1) / span;
	if (!(scl <= FLT_MAX)) return;   /* span below ~3e-36: scl is +Inf and every bin NaN */
	size_t hist[nBins] = {0};
	for (int i = 0; i < nvox; i++) {
		if (!(img[i] >= -DBL_MAX && img[i] <= DBL_MAX)) continue;
		int b = (int)round((img[i] - mn) * scl);
		hist[b < 0 ? 0 : (b >= nBins ? nBins - 1 : b)]++;
	}
	size_t n = 0, lo = 0;
	while (n < n2pct) n += hist[lo++];
	lo--;
	n = 0;
	int hi = nBins;
	while (n < n2pct) n += hist[--hi];
	if ((int)lo == hi) {   /* most voxels share one bin: widen to the nearest occupied ones */
		int ok = -1;
		while (ok != 0) {
			if (lo > 0 && hist[--lo] > 0) ok = 0;
			if (ok != 0 && hi < nBins - 1 && hist[++hi] > 0) ok = 0;
			if (lo == 0 && hi == nBins - 1) ok = 0;
		}
	}
	*pct2 = lo / scl + mn;
	*pct98 = hi / scl + mn;
}
int mesh_isolevels(const float *img, int nvox, float lev[3]) {
	float mn, mx;
	mesh_robust_range(img, nvox, &mn, &mx);
	float span = mx - mn;
	if (!(mn < mx) || !(span <= DBL_MAX)) return 1;   /* no variability */
	enum { nBin = 256 };
	float scl = (nBin - 1) / span;
	if (!(scl <= FLT_MAX)) return 1;
	int H[nBin] = {0};
	for (int i = 0; i < nvox; i++) {
		if (!(img[i] >= -DBL_MAX && img[i] <= DBL_MAX)) continue;
		int idx = (int)round((img[i] - mn) * scl);
		H[MAX(MIN(idx, nBin - 1), 0)]++;
	}
	double Sum = 0.0, *P = (double *)mesh_malloc(nBin * nBin, sizeof(double)), *S = (double *)mesh_malloc(nBin * nBin, sizeof(double));
	for (int v = 0; v < nBin; v++) Sum += H[v];
	P[0] = H[0];
	S[0] = H[0];
	for (int v = 1; v < nBin; v++) {
		double Prob = H[v] / Sum;
		P[v] = P[v - 1] + Prob;
		S[v] = S[v - 1] + (v + 1) * Prob;
	}
	for (int u = 1; u < nBin; u++)
		for (int v = u; v < nBin; v++) {
			P[u * nBin + v] = P[v] - P[u - 1];
			S[u * nBin + v] = S[v] - S[u - 1];
		}
	for (int u = 0; u < nBin; u++)   /* Liao eq. 29 */
		for (int v = u; v < nBin; v++)
			if (P[u * nBin + v] != 0) P[u * nBin + v] = (S[u * nBin + v] * S[u * nBin + v]) / P[u * nBin + v];
	int lo = nBin / 4, mi = nBin / 2, hi = (3 * nBin) / 4;
	double best = P[lo] + P[(lo + 1) * nBin + mi] + P[(mi + 1) * nBin + hi] + P[(hi + 1) * nBin + nBin - 1];
	for (int l = 0; l < nBin - 3; l++)
		for (int m = l + 1; m < nBin - 2; m++)
			for (int h = m + 1; h < nBin - 1; h++) {
				double v = P[l] + P[(l + 1) * nBin + m] + P[(m + 1) * nBin + h] + P[(h + 1) * nBin + nBin - 1];
				if (v > best) { lo = l; mi = m; hi = h; best = v; }
			}
	free(P);
	free(S);
	lev[0] = lo / scl + mn;
	lev[1] = mi / scl + mn;
	lev[2] = hi / scl + mn;
	return 0;
}

int mesh_parse_opt(MeshOpts *o, const char *flag, const char *val) {
	if (strlen(flag) != 2 || flag[0] != '-')
		return 0;
	switch (flag[1]) {
	case 'b': o->fillBubbles = atoi(val); break;
	case 'l': o->onlyLargest = atoi(val); break;
	case 'n':
		o->engine = atoi(val);
#ifndef HAVE_QUADRIC2
		if (o->engine) {
			fprintf(stderr, "-n 1 needs a build with the half-edge simplifier (Q2=1 make / -DENABLE_QUADRIC2=ON)\n");
			return -1;
		}
#endif
		break;
	case 'o': o->originalMC = atoi(val); break;
	case 'p': o->preSmooth = atoi(val) > 0; break;
	case 'q': o->quality = atoi(val); break;
	case 'r':
		o->reduceFraction = atof(val);
		if (!(o->reduceFraction > 0.0f && o->reduceFraction <= 1.0f)) {
			fprintf(stderr, "Mesh reduction factor should be > 0 and <= 1 (1 = no simplification).\n");
			return -1;
		}
		break;
	case 's': o->postSmooth = atoi(val); break;
	case 'v': o->verbose = atoi(val); break;
	default: return 0;
	}
	return 1;
}

/* the tail of every pipeline: smooth, simplify, save; frees the mesh */
#define MESH_WRITE_FAILED 2   /* distinct from "nothing to mesh", so the atlas can tell them apart */
static int mesh_finish(vec3d *pts, vec3i *tris, int npt, int ntri, const MeshOpts *o, const char *outnm) {
	double startTime = clockMsec();
	if (o->postSmooth > 0) {
		laplacian_smoothHC(pts, tris, npt, ntri, 0.1, 0.5, o->postSmooth, true, (o->quality > 1));
		if (o->verbose) {
			printfx("post-smooth: %ld ms\n", timediff(startTime, clockMsec()));
			mesh_report(tris, pts, ntri, npt, "mesh check (smoothed)");
		}
		startTime = clockMsec();
	}
	/* -r 1 means untouched; the lossless finish rides -q 2 inside the simplification */
	if (o->targetFaces > 0 ? o->targetFaces < ntri : o->reduceFraction < 1.0) {
		int startVert = npt;
		int startTri = ntri;
		int target = o->targetFaces > 0 ? o->targetFaces : (int)round((float)ntri * o->reduceFraction);
		mesh_simplify(&pts, &tris, &npt, &ntri, target, o->quality, o->engine, o->verbose);
		if (o->verbose) {
			printfx("simplify vertices %d->%d triangles %d->%d (r = %g): %ld ms\n", startVert, npt, startTri, ntri, (float)ntri / (float)startTri, timediff(startTime, clockMsec()));
			mesh_report(tris, pts, ntri, npt, "mesh check (simplified)");
		}
		startTime = clockMsec();
	}
	int ret = save_mesh(outnm, tris, pts, ntri, npt, (o->quality > 0));
	if (ret != EXIT_SUCCESS) {
		fprintf(stderr, "Unable to write mesh %s\n", outnm);
		ret = MESH_WRITE_FAILED;
	}
	else if (o->verbose)
		printfx("save to disk: %ld ms\n", timediff(startTime, clockMsec()));
	free(tris);
	free(pts);
	return ret;
}

int mesh_volume(float *img, const int dim[3], const float sto[3][4], const MeshOpts *o, const char *outnm) {
	vec3d *pts = NULL;
	vec3i *tris = NULL;
	int ntri, npt;
	if (meshify(img, dim, o->originalMC, o->isolevel, &tris, &pts, &ntri, &npt, o->preSmooth, o->onlyLargest, o->fillBubbles, o->verbose) != EXIT_SUCCESS)
		return EXIT_FAILURE;
	apply_sform(tris, pts, ntri, npt, sto);
	if (o->verbose)
		mesh_report(tris, pts, ntri, npt, "mesh check (marching cubes)");
	return mesh_finish(pts, tris, npt, ntri, o, outnm);
}

/* Faces on the same three vertices.  A same-winding copy is deleted.  Opposite-winding pairs are
   joined into components across edges no other face uses; a component is kept (one copy each) if
   it is a closed doubled shell or meets the rest of the mesh on an edge of odd valence, else it is
   a zero-volume pocket and goes whole (mni152_2009.mz3: 41 pairs, edges of 2 or 4).  Kept copies
   are oriented by BFS from their neighbours, and orphaned vertices are dropped.  O(n), no qsort. */
static size_t hash3(int a, int b, int c, size_t mask) { return (((size_t)a * 73856093u) ^ ((size_t)b * 19349663u) ^ ((size_t)c * 83492791u)) & mask; }
static void sort3(int v[3]) {
	int t;
	if (v[0] > v[1]) { t = v[0]; v[0] = v[1]; v[1] = t; }
	if (v[1] > v[2]) { t = v[1]; v[1] = v[2]; v[2] = t; }
	if (v[0] > v[1]) { t = v[0]; v[0] = v[1]; v[1] = t; }
}
static int tri_edge_dir(vec3i f, int lo, int hi) {
	int v[3] = { f.x, f.y, f.z };
	for (int e = 0; e < 3; e++) {
		int a = v[e], b = v[(e + 1) % 3];
		if (a == lo && b == hi) return 1;
		if (a == hi && b == lo) return -1;
	}
	return 0;
}
/* Edges of the opposite-winding reps: open addressing on the sorted pair, key -1 = empty */
typedef struct { size_t mask; int64_t *key; int *pair_cnt, *other_cnt, *other_dir, *ep0, *ep1; } DupEdges;
static size_t dup_slot(const DupEdges *E, int a, int b) {   /* the edge's slot, or the empty slot it would take */
	int lo = MIN(a, b), hi = MAX(a, b);
	int64_t key = (int64_t)lo * INT_MAX + hi;
	size_t h = hash3(lo, hi, 0, E->mask);
	while (E->key[h] >= 0 && E->key[h] != key) h = (h + 1) & E->mask;
	return h;
}
static void flip_tri(vec3i *t) { int s = t->y; t->y = t->z; t->z = s; }
/* A kept rep beside exactly one unique face (and no other rep) takes that face's orientation and seeds the BFS */
static void dup_seed(const DupEdges *E, vec3i *tris, const int *pidx, int p, uint8_t *vis, int *q, int *qt) {
	vec3i *t = &tris[pidx[p]];
	int v[3] = { t->x, t->y, t->z }, votes = 0, has_seed = 0;
	for (int e = 0; e < 3; e++) {
		int a = v[e], b = v[(e + 1) % 3];
		size_t h = dup_slot(E, a, b);
		if (E->other_cnt[h] == 1 && E->pair_cnt[h] == 1) { has_seed = 1; votes += ((a < b) ? 1 : -1) * E->other_dir[h]; }
	}
	if (!has_seed) return;
	if (votes > 0) flip_tri(t);
	vis[p] = 1; q[(*qt)++] = p;
}
static int drop_duplicate_faces(vec3i *tris, int ntri, vec3d *pts, int *npt) {
	size_t cap = 1;
	while (cap < 2 * (size_t)ntri) cap <<= 1;
	int *slot = (int *)mesh_malloc(cap, sizeof(int)), npair = 0, nout = 0;
	uint8_t *state = (uint8_t *)mesh_calloc(ntri, 1); /* 0: unique, 1: dropped, 2: opposite-winding group rep */
	memset(slot, -1, cap * sizeof(int));
	for (int t = 0; t < ntri; t++) {
		int k[3] = { tris[t].x, tris[t].y, tris[t].z };
		sort3(k);
		for (size_t h = hash3(k[0], k[1], k[2], cap - 1);; h = (h + 1) & (cap - 1)) {
			int u = slot[h];
			if (u < 0) { slot[h] = t; break; }
			int m[3] = { tris[u].x, tris[u].y, tris[u].z };
			sort3(m);
			if (m[0] != k[0] || m[1] != k[1] || m[2] != k[2]) continue;
			int a = tris[t].x, b = tris[t].y;
			bool same = (tris[u].x == a && tris[u].y == b) || (tris[u].y == a && tris[u].z == b) || (tris[u].z == a && tris[u].x == b);
			state[t] = 1;
			if (!same && state[u] == 0) { state[u] = 2; npair++; }
			break;
		}
	}
	if (npair) {   /* decide per connected component of opposite-winding reps, then BFS-orient kept reps */
		DupEdges E;
		size_t ecap = 1;
		while (ecap < 8 * (size_t)npair) ecap <<= 1;
		E.mask = ecap - 1;
		E.key = (int64_t *)mesh_malloc(ecap, sizeof(int64_t));
		E.pair_cnt = (int *)mesh_calloc(ecap, sizeof(int));
		E.other_cnt = (int *)mesh_calloc(ecap, sizeof(int));
		E.other_dir = (int *)mesh_calloc(ecap, sizeof(int));
		E.ep0 = (int *)mesh_malloc(ecap, sizeof(int));
		E.ep1 = (int *)mesh_malloc(ecap, sizeof(int));
		int *pidx = (int *)mesh_malloc(npair, sizeof(int)), *puf = (int *)mesh_malloc(npair, sizeof(int));
		for (size_t i = 0; i < ecap; i++) { E.key[i] = -1; E.ep0[i] = E.ep1[i] = -1; }
		for (int t = 0, p = 0; t < ntri; t++) if (state[t] == 2) { pidx[p] = t; puf[p] = p; p++; }
		for (int p = 0; p < npair; p++) {
			int t = pidx[p], v[3] = { tris[t].x, tris[t].y, tris[t].z };
			for (int e = 0; e < 3; e++) {
				int a = v[e], b = v[(e + 1) % 3];
				size_t h = dup_slot(&E, a, b);
				if (E.key[h] < 0) { E.key[h] = (int64_t)MIN(a, b) * INT_MAX + MAX(a, b); E.ep0[h] = p; }
				else if (E.ep1[h] < 0) E.ep1[h] = p;
				E.pair_cnt[h]++;
			}
		}
		for (int t = 0; t < ntri; t++) {
			if (state[t] != 0) continue;
			int v[3] = { tris[t].x, tris[t].y, tris[t].z };
			for (int e = 0; e < 3; e++) {
				int a = v[e], b = v[(e + 1) % 3];
				size_t h = dup_slot(&E, a, b);
				if (E.key[h] >= 0) { E.other_cnt[h]++; E.other_dir[h] += (a < b) ? 1 : -1; }
			}
		}
		/* join components only across pure manifold candidate edges (other_cnt == 0 && pair_cnt == 2),
		   so a candidate at a non-manifold junction cannot drag an attached pocket into a shell */
		for (size_t h = 0; h < ecap; h++)
			if (E.key[h] >= 0 && E.other_cnt[h] == 0 && E.pair_cnt[h] == 2) mc_union(puf, E.ep0[h], E.ep1[h]);
		/* two-step decision: first keep components forced by an unambiguous odd boundary
		   (pair_cnt == 1) or closed doubled shells (all_closed), updating other_cnt so attached
		   pockets at a shared junction see the resolved even valence; then decide the rest */
		uint8_t *has_unambig = (uint8_t *)mesh_calloc(npair, 1), *all_closed = (uint8_t *)mesh_malloc(npair, 1);
		uint8_t *keep_comp = (uint8_t *)mesh_calloc(npair, 1), *vis = (uint8_t *)mesh_calloc(npair, 1);
		int *q = (int *)mesh_malloc(npair, sizeof(int)), qh = 0, qt = 0;
		memset(all_closed, 1, (size_t)npair);
		for (int p = 0; p < npair; p++) {
			int r = mc_find(puf, p), t = pidx[p], v[3] = { tris[t].x, tris[t].y, tris[t].z };
			for (int e = 0; e < 3; e++) {
				size_t h = dup_slot(&E, v[e], v[(e + 1) % 3]);
				if ((E.other_cnt[h] & 1) && E.pair_cnt[h] == 1) has_unambig[r] = 1;
				if (E.pair_cnt[h] < 2) all_closed[r] = 0;
			}
		}
		for (int p = 0; p < npair; p++) {
			int r = mc_find(puf, p);
			if (!(has_unambig[r] || all_closed[r])) continue;
			keep_comp[r] = 1;
			state[pidx[p]] = 0;
			dup_seed(&E, tris, pidx, p, vis, q, &qt);
		}
		for (int p = 0; p < npair; p++) {   /* step-one reps become ordinary faces for step two */
			if (state[pidx[p]] != 0) continue;
			int t = pidx[p], v[3] = { tris[t].x, tris[t].y, tris[t].z };
			for (int e = 0; e < 3; e++) {
				int a = v[e], b = v[(e + 1) % 3];
				size_t h = dup_slot(&E, a, b);
				E.other_cnt[h]++;
				E.other_dir[h] += (a < b) ? 1 : -1;
				E.pair_cnt[h]--;
			}
		}
		for (int p = 0; p < npair; p++) {
			int r = mc_find(puf, p), t = pidx[p], v[3] = { tris[t].x, tris[t].y, tris[t].z };
			if (!keep_comp[r])
				for (int e = 0; e < 3; e++) if (E.other_cnt[dup_slot(&E, v[e], v[(e + 1) % 3])] & 1) keep_comp[r] = 1;
		}
		for (int p = 0; p < npair; p++) {
			int t = pidx[p];
			if (state[t] == 0) continue;
			if (!keep_comp[mc_find(puf, p)]) { state[t] = 1; continue; }
			state[t] = 0;
			dup_seed(&E, tris, pidx, p, vis, q, &qt);
		}
		for (int seed = -1; ; ) {
			while (qh < qt) {
				int u = q[qh++], tu = pidx[u], v[3] = { tris[tu].x, tris[tu].y, tris[tu].z };
				for (int e = 0; e < 3; e++) {
					int a = v[e], b = v[(e + 1) % 3];
					size_t h = dup_slot(&E, a, b);
					if (E.ep1[h] < 0) continue;
					int nb = (E.ep0[h] == u) ? E.ep1[h] : E.ep0[h];
					if (vis[nb] || state[pidx[nb]] != 0 || mc_find(puf, nb) != mc_find(puf, u)) continue;
					if (((a < b) ? 1 : -1) == tri_edge_dir(tris[pidx[nb]], MIN(a, b), MAX(a, b))) flip_tri(&tris[pidx[nb]]);
					vis[nb] = 1; q[qt++] = nb;
				}
			}
			for (seed++; seed < npair; seed++)
				if (state[pidx[seed]] == 0 && !vis[seed]) { vis[seed] = 1; q[qt++] = seed; break; }
			if (seed >= npair) break;
		}
		free(q); free(vis); free(has_unambig); free(all_closed); free(keep_comp); free(pidx); free(puf);
		free(E.key); free(E.pair_cnt); free(E.other_cnt); free(E.other_dir); free(E.ep0); free(E.ep1);
	}
	for (int t = 0; t < ntri; t++)
		if (state[t] == 0) tris[nout++] = tris[t];
	free(slot);
	free(state);
	if (nout < ntri) {   /* drop vertices only the removed faces used */
		int *remap = (int *)mesh_malloc(*npt, sizeof(int)), np = 0;
		memset(remap, -1, (size_t)*npt * sizeof(int));
		for (int t = 0; t < nout; t++) remap[tris[t].x] = remap[tris[t].y] = remap[tris[t].z] = 0;
		for (int i = 0; i < *npt; i++) if (!remap[i]) { remap[i] = np; pts[np++] = pts[i]; }
		for (int t = 0; t < nout; t++) { tris[t].x = remap[tris[t].x]; tris[t].y = remap[tris[t].y]; tris[t].z = remap[tris[t].z]; }
		*npt = np;
		free(remap);
	}
	return nout;
}

int mesh_arrays(vec3d *pts, vec3i *tris, int npt, int ntri, const MeshOpts *o, const char *outnm) {
	if (o->verbose)
		mesh_report(tris, pts, ntri, npt, "mesh check (input)");
	int nin = ntri;
	ntri = drop_duplicate_faces(tris, ntri, pts, &npt);
	if (ntri < 1) {
		fprintf(stderr, "Every face is a duplicate\n");
		free(tris);
		free(pts);
		return EXIT_FAILURE;
	}
	if (ntri < nin && o->verbose)
		printfx("removed %d duplicate faces\n", nin - ntri);
	return mesh_finish(pts, tris, npt, ntri, o, outnm);
}

int mesh_file(const char *innm, const char *outnm, const MeshOpts *o) {
	vec3d *pts = NULL;
	vec3i *tris = NULL;
	int ntri, npt;
	if (read_mz3(innm, &pts, &tris, &npt, &ntri) != EXIT_SUCCESS)
		return EXIT_FAILURE;
	return mesh_arrays(pts, tris, npt, ntri, o, outnm);
}

#define MESH_MAX_LABEL 65535 /* each label is a pass over the volume: more is a mistaken image, not an atlas */
#define MESH_LABEL_LEN 32

int mesh_atlas(const float *img, const int dim[3], const float sto[3][4], const char *labelFile, MeshOpts o, const char *outnm) {
	if ((int64_t)dim[0] * dim[1] * dim[2] > INT_MAX || dim[0] < 1 || dim[1] < 1 || dim[2] < 1)
		return EXIT_FAILURE;
	int nvox = dim[0] * dim[1] * dim[2];
	float mx = -FLT_MAX;
	for (int i = 0; i < nvox; i++)
		if (img[i] > mx) // NaN never is
			mx = img[i];
	if (!(mx >= 1.0f && mx <= MESH_MAX_LABEL)) {
		fprintf(stderr, "intensity range not consistent with an indexed atlas (maximum %g, expected 1..%d)\n", mx, MESH_MAX_LABEL);
		return EXIT_FAILURE;
	}
	int nLabel = (int)mx;
	/* one pass records each present label's tight bbox, so absent IDs cost nothing and present
	   ones only allocate/smooth/march their own subvolume instead of the full atlas */
	int (*bbox)[6] = (int (*)[6])mesh_malloc(nLabel + 1, sizeof(*bbox));
	for (int i = 0; i <= nLabel; i++) {
		bbox[i][0] = bbox[i][1] = bbox[i][2] = INT_MAX;
		bbox[i][3] = bbox[i][4] = bbox[i][5] = -1;
	}
	int nx = dim[0], ny = dim[1], nz = dim[2];
	for (int z = 0, j = 0; z < nz; z++)
		for (int y = 0; y < ny; y++)
			for (int x = 0; x < nx; x++, j++) {
				float v = img[j];
				if (!(v > 0.5f && v < nLabel + 0.5f)) continue;
				int i = (int)(v + 0.5f);
				if ((v > i - 0.5f) && (v < i + 0.5f)) {
					int *b = bbox[i];
					if (x < b[0]) b[0] = x;
					if (x > b[3]) b[3] = x;
					if (y < b[1]) b[1] = y;
					if (y > b[4]) b[4] = y;
					if (z < b[2]) b[2] = z;
					if (z > b[5]) b[5] = z;
				}
			}
	char(*names)[MESH_LABEL_LEN] = (char(*)[MESH_LABEL_LEN])mesh_calloc(nLabel + 1, MESH_LABEL_LEN);   /* "" = unnamed */
	if (strcmp("1", labelFile) != 0) { // "index;name" per line
		FILE *fp = fopen(labelFile, "rt");
		if (fp == NULL)
			printfx("Unable to find atlas names '%s'\n", labelFile);
		else {
			char str[1024];
			while (fgets(str, sizeof(str), fp)) {
				char *index = strtok(str, ";"), *name = strtok(NULL, ";");
				if (!index || !name)
					continue;
				int i = atoi(index);
				if ((i < 0) || (i > nLabel))
					continue;
				snprintf(names[i], MESH_LABEL_LEN, "%s", name);   /* the ".k<id>" suffix is added whole when naming the file */
				for (char *c = names[i]; *c; c++) // remove illegal characters, e.g. 'PACo/Pir' -> 'PACo-Pir'
					if ((signed char)*c < 1 || strchr(" ,/\\%*\t\n\v\r", *c))
						*c = '-';
			}
			fclose(fp);
		}
	}
	char *basenm = (char *)mesh_malloc(strlen(outnm) + 1, 1);
	strcpy(basenm, outnm);
	strip_ext(basenm); // ~/file.gii -> ~/file
	const char *ext = outnm + strlen(basenm);
	o.onlyLargest = false;
	o.isolevel = 0.5;
	int nOK = 0, nBad = 0;
#pragma omp parallel for reduction(+ : nOK, nBad) schedule(dynamic)
	for (int i = 1; i <= nLabel; i++) {
		printfx("%d/%d\n", i, nLabel);
		if (bbox[i][3] < 0) {
			printfx("Skipping %d: no voxels with this intensity\n", i);
			continue;
		}
		int pad = o.preSmooth ? 3 : 2, minDim = o.preSmooth ? 5 : 2;
		int c0[3], c1[3], cdim[3];
		for (int d = 0; d < 3; d++) {
			c0[d] = MAX(0, bbox[i][d] - pad);
			c1[d] = MIN(dim[d] - 1, bbox[i][3 + d] + pad);
			int want = MIN(dim[d], minDim);
			if (c1[d] - c0[d] + 1 < want) {
				c1[d] = MIN(dim[d] - 1, c0[d] + want - 1);
				if (c1[d] - c0[d] + 1 < want) c0[d] = MAX(0, c1[d] - want + 1);
			}
			cdim[d] = c1[d] - c0[d] + 1;
		}
		size_t cnvox = (size_t)cdim[0] * cdim[1] * cdim[2];
		float *imgbinary = (float *)mesh_malloc(cnvox, sizeof(float));
		int n1 = 0;
		float lo = i - 0.5f;
		float hi = i + 0.5f;
		size_t dst = 0;
		for (int z = c0[2]; z <= c1[2]; z++)
			for (int y = c0[1]; y <= c1[1]; y++) {
				const float *src = img + ((size_t)z * ny + y) * nx + c0[0];
				for (int x = 0; x < cdim[0]; x++) {
					int n = (src[x] > lo) && (src[x] < hi);
					imgbinary[dst++] = (float)n;
					n1 += n;
				}
			}
		if (n1 > 0) {
			float csto[3][4];
			for (int r = 0; r < 3; r++) {
				csto[r][0] = sto[r][0];
				csto[r][1] = sto[r][1];
				csto[r][2] = sto[r][2];
				csto[r][3] = sto[r][3] + sto[r][0] * c0[0] + sto[r][1] * c0[1] + sto[r][2] * c0[2];
			}
			size_t len = strlen(basenm) + strlen(names[i]) + strlen(ext) + 16;
			char *outi = (char *)mesh_malloc(len, 1);
			if (names[i][0])
				snprintf(outi, len, "%s%s.k%d%s", basenm, names[i], i, ext);
			else
				snprintf(outi, len, "%s%d%s", basenm, i, ext);
			int ret = mesh_volume(imgbinary, cdim, csto, &o, outi);
			nOK += (ret == EXIT_SUCCESS);
			nBad += (ret == MESH_WRITE_FAILED);
			free(outi);
		}
		free(imgbinary);
	}
	free(basenm);
	free(names);
	free(bbox);
	printfx("Converted %d regions of interest\n", nOK);
	return (nOK && !nBad) ? EXIT_SUCCESS : EXIT_FAILURE;
}
