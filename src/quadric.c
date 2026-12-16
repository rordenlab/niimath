/////////////////////////////////////////////
//
// Mesh Simplification Tutorial
//
// (C) by Sven Forstmann in 2014
//
// License : MIT
// http://opensource.org/licenses/MIT
//
//https://github.com/sp4cerat/Fast-Quadric-Mesh-Simplification
//
// 5/2016: Chris Rorden created minimal version for OSX/Linux/Windows compile
// 1/2022: Chris Rorden ported from C++ to pure C

#include <stdbool.h>
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <string.h>
#ifdef _MSC_VER

#else
 #include <unistd.h>
#endif
#include <time.h>
#include "meshtypes.h"
#include "quadric.h"
#include "meshify.h"
#include <float.h> //FLT_EPSILON, DBL_EPSILON
#include <limits.h>
#ifdef __cplusplus   /* nii2mesh builds this file as C++ (em++, g++) */
#define restrict __restrict
#endif

typedef double TSymetricMatrix[10];
typedef uint32_t TRef;
/* tid < 2^30: every face count is capped at MESH_MAX_COUNT (INT_MAX/9) */
#define REF_MAKE(tid, tv) (((uint32_t)(tid) << 2) | (uint32_t)(tv))
#define REF_TID(r) ((int)((r) >> 2))
#define REF_TV(r) ((int)((r) & 3u))
struct TVertex { vec3d p;int tstart,tcount;TSymetricMatrix q;int border;};
struct TTriangle{
	double err[4];
	int v[3];
	float n[3];
	uint8_t dirty, deleted;
};

void symMat1(TSymetricMatrix ret, double c){
	for (int i = 0; i < 10; i++)
		ret[i] = c;
} // symMat()

void symMat4(TSymetricMatrix ret, double a,double b,double c,double d){
	ret[0] = a*a; ret[1] = a*b; ret[2] = a*c; ret[3] = a*d;
	ret[4] = b*b; ret[5] = b*c; ret[6] = b*d;
	ret[7] = c*c; ret[8] = c*d;
	ret[9] = d*d;
}// symMat2()

void symMat10(TSymetricMatrix ret, double m11, double m12, double m13, double m14, double m22, double m23, double m24, double m33, double m34, double m44){
	ret[0] = m11; ret[1] = m12; ret[2] = m13; ret[3] = m14;
	ret[4] = m22; ret[5] = m23; ret[6] = m24;
	ret[7] = m33; ret[8] = m34;
	ret[9] = m44;
} // symMat3()

void symMatAdd(TSymetricMatrix ret, TSymetricMatrix n, TSymetricMatrix m) {
	symMat10(ret, n[0]+m[0], n[1]+m[1], n[2]+m[2], n[3]+m[3], n[4]+m[4],
	n[5]+m[5], n[6]+m[6], n[7]+m[7], n[8]+m[8], n[9]+m[9]);
} // symMatAdd()

double symMatDet(TSymetricMatrix m, int a11, int a12, int a13, int a21, int a22, int a23, int a31, int a32, int a33) {
	return m[a11]*m[a22]*m[a33] + m[a13]*m[a21]*m[a32] + m[a12]*m[a23]*m[a31]
	- m[a13]*m[a22]*m[a31] - m[a11]*m[a23]*m[a32]- m[a12]*m[a21]*m[a33];
} // symMatDet()

static inline vec3d ptf(double x, double y, double z) {
	return (vec3d){.x = x, .y = y, .z = z};
}// ptf()

static inline vec3d vCross(vec3d v1, vec3d v2) { //cross-product
	return ptf(v1.y * v2.z - v1.z * v2.y, v1.z * v2.x - v1.x * v2.z,
		v1.x * v2.y - v1.y * v2.x);
}

static inline  vec3d vSum(vec3d a, vec3d b){ //add two vectors
	return ptf(a.x+b.x, a.y+b.y, a.z+b.z);
}

static inline vec3d vSubtract(vec3d a, vec3d b){
	return ptf(a.x-b.x, a.y-b.y, a.z-b.z);
}

static inline void vNormalize(vec3d *v){ //make vector unit length
	double len = sqrt( (v->x*v->x) + (v->y*v->y) + (v->z*v->z));
	if (len <= 0) len = 0.001;
	v->x = v->x / len;
	v->y = v->y / len;
	v->z = v->z / len;
}

static inline double vDot (vec3d a,vec3d b){ //dot product
	return a.x*b.x + a.y*b.y + a.z*b.z;
} // vDot()

static inline vec3d vMult(vec3d a, double v){ //multiply
	return ptf(a.x*v, a.y*v, a.z*v);
} // vMult()

double vertex_error(TSymetricMatrix q, double x, double y, double z){
	return q[0]*x*x + 2*q[1]*x*y + 2*q[2]*x*z + 2*q[3]*x + q[4]*y*y
	+ 2*q[5]*y*z + 2*q[6]*y + q[7]*z*z + 2*q[8]*z + q[9];
} // vertex_error()

double calculate_error(int id_v1, int id_v2, vec3d *p_result, struct TVertex vertices[]) {
	TSymetricMatrix q;
	symMatAdd(q, vertices[id_v1].q, vertices[id_v2].q);
	int border = vertices[id_v1].border + vertices[id_v2].border;
	double det = symMatDet(q, 0, 1, 2, 1, 4, 5, 2, 5, 7);
	if (( det != 0.0) && ( border == 0)) {
		// q_delta is invertible
		p_result->x = -1.0/det*(symMatDet(q,1, 2, 3, 4, 5, 6, 5, 7 , 8));  // vx = A41/det(q_delta)
		p_result->y =  1.0/det*(symMatDet(q,0, 2, 3, 1, 5, 6, 2, 7 , 8));  // vy = A42/det(q_delta)
		p_result->z = -1.0/det*(symMatDet(q,0, 1, 3, 1, 4, 6, 2, 5,  8));  // vz = A43/det(q_delta)
		return vertex_error(q, p_result->x, p_result->y, p_result->z);
	}
	// det = 0 -> try to find best result
	vec3d p1 = vertices[id_v1].p;
	vec3d p2 = vertices[id_v2].p;
	vec3d p3 = vMult(vSum(p1, p2), 0.5);
	double error1 = vertex_error(q, p1.x,p1.y,p1.z);
	double error2 = vertex_error(q, p2.x,p2.y,p2.z);
	double error3 = vertex_error(q, p3.x,p3.y,p3.z);
	double error = fmin(error1, fmin(error2, error3));
	if (error1 == error) *p_result = p1;
	if (error2 == error) *p_result = p2;
	if (error3 == error) *p_result = p3;
	return error;
}

#define loopi(start_l,end_l) for ( int i=start_l;i<end_l;++i )
#define loopj(start_l,end_l) for ( int j=start_l;j<end_l;++j )
#define loopk(start_l,end_l) for ( int k=start_l;k<end_l;++k )

#ifndef MAX
#define MAX(a,b) (((a)>(b))?(a):(b))
#endif

void update_mesh(int iteration, struct TTriangle triangles[], struct TVertex vertices[], TRef refs[], int *nrefs, int* nTri, int* nVert) {
	if (iteration>0) { // compact triangles
		int dst = 0;
		for (int i = 0; i < *nTri; i++) {
			if(!triangles[i].deleted) {
				triangles[dst] = triangles[i];
				dst = dst + 1;
			}//if not deleted
		} //for each triangle
		*nTri = dst;
		//realloc(triangles, dst); //<- we never resize
	} //if iteration > 0
	loopi(0,*nVert) {
		vertices[i].tstart=0;
		vertices[i].tcount=0;
	}
	loopi(0,*nTri)
		loopj(0,3) vertices[triangles[i].v[j]].tcount++;
	int tstart=0;
	loopi(0,*nVert) {
		vertices[i].tstart=tstart;
		tstart+=vertices[i].tcount;
		vertices[i].tcount=0;
	}
	*nrefs = tstart;   /* the total: appends start past the LAST fan, not inside it (that overwrote
	                      the highest-id vertex's refs and opened holes when it collapsed late) */
	loopi(0,*nTri) {
		struct TTriangle *t=&triangles[i];
		loopj(0,3) {
			struct TVertex* v=&vertices[t->v[j]];
			refs[v->tstart+v->tcount]=REF_MAKE(i, j);
			v->tcount++;
		}
	}
	if( iteration != 0 ) return;
	// Init Quadrics by Plane & Edge Errors
	//
	// required at the beginning ( iteration == 0 )
	// recomputing during the simplification is not required,
	// but mostly improves the result for closed meshes
	//
	// Identify boundary : vertices[].border=0,1
	//std::vector<int> vcount,vids;
	loopi(0,*nVert)
		vertices[i].border=0;
	/* a border vertex has a neighbour it shares exactly one face with.  Neighbour counts live in a
	   per-vertex-id array, reset after each fan: O(valence), where scanning a list of unique ids was
	   O(valence^2) and hung on a hub vertex (one shared by 100k faces: minutes) */
	int *vids = (int *)mesh_malloc(*nVert, sizeof(int));
	int *vcount = (int *)mesh_calloc(*nVert, sizeof(int));
	loopi(0,*nVert) {
		int nvcount = 0;
		struct TVertex* v=&vertices[i];
		loopj(0,v->tcount) {
			struct TTriangle *t=&triangles[REF_TID(refs[v->tstart+j])];
			loopk(0,3) {
				int id=t->v[k];
				if (vcount[id]++ == 0)
					vids[nvcount++] = id;
			}
		}
		loopj(0,nvcount) {
			if(vcount[vids[j]]==1)
				vertices[vids[j]].border=1;
			vcount[vids[j]] = 0;
		}
	}
	free(vcount);
	free(vids);
	//initialize errors
	loopi(0,*nVert)
		symMat1(vertices[i].q, 0.0);
	loopi(0,*nTri) {
		struct TTriangle *t=&triangles[i];
		vec3d n,p[3];
		loopj(0,3) p[j]=vertices[t->v[j]].p;
		n = vCross(vSubtract(p[1],p[0]),vSubtract(p[2],p[0]));
		vNormalize(&n);
		t->n[0]=(float)n.x; t->n[1]=(float)n.y; t->n[2]=(float)n.z;
		loopj(0,3) {
			TSymetricMatrix q;
			symMat4(q, n.x,n.y,n.z,-vDot(n,p[0]));
			symMatAdd(vertices[t->v[j]].q, vertices[t->v[j]].q, q);
		}
	}
	loopi(0,*nTri) {
		// Calc Edge Error
		struct TTriangle *t=&triangles[i];
		vec3d p;
		loopj(0,3) t->err[j]=calculate_error(t->v[j],t->v[(j+1)%3],&p, vertices);
		t->err[3]=fmin(t->err[0],fmin(t->err[1],t->err[2]));
	}
}

void compact_mesh(struct TTriangle triangles[], struct TVertex vertices[], int* nTri, int* nVert){
		int dst=0;
		loopi(0,*nVert)
			vertices[i].tcount=0;
		loopi(0,*nTri) {
			if(!triangles[i].deleted){
				struct TTriangle t=triangles[i];
				triangles[dst++]=t;
				loopj(0,3)vertices[t.v[j]].tcount=1;
			}
		}
		* nTri = dst;
		dst=0;
		loopi(0, *nVert) {
			if(vertices[i].tcount) {
				vertices[i].tstart=dst;
				vertices[dst].p=vertices[i].p;
				dst++;
			}
		}
		loopi(0,*nTri){
			struct TTriangle *t=&triangles[i];
			loopj(0,3)t->v[j]=vertices[t->v[j]].tstart;
		}
		* nVert = dst;
}

void update_triangles(int i0, struct TVertex* v, bool *deleted, int* deleted_triangles, struct TTriangle triangles[], TRef refs[], struct TVertex vertices[], int * nrefs, uint8_t *dead){
	vec3d p;
	loopk(0,v->tcount) {
		TRef r=refs[v->tstart+k];
		int tid = REF_TID(r);
		struct TTriangle *t=&triangles[tid];
		if(t->deleted)continue;
		if(deleted[k]) {
			t->deleted=1;
			if (dead) dead[tid] = 1;
			*deleted_triangles = *deleted_triangles + 1;
			continue;
		}
		{	/* Only the two edges touching the moved vertex change; the opposite edge's endpoints
			   and quadrics are untouched, so its error is still valid (sp4cerat/#46).  One third
			   fewer calculate_error calls in the hot path, bit-identical output. */
			int s = REF_TV(r), s2 = (s + 2) % 3;
			t->v[s]=i0;
			t->dirty=1;
			t->err[s]=calculate_error(t->v[s],t->v[(s+1)%3],&p, vertices);
			t->err[s2]=calculate_error(t->v[s2],t->v[s],&p, vertices);
			t->err[3]=fmin(t->err[0],fmin(t->err[1],t->err[2]));
		}
		refs[*nrefs] = r;
		*nrefs = *nrefs + 1;
	}
}

static bool flipped(vec3d p, int i1, const struct TVertex *v0, bool *deleted, struct TTriangle triangles[], TRef refs[], struct TVertex vertices[]) {
	loopk(0,v0->tcount) {
		TRef r = refs[v0->tstart+k];
		struct TTriangle *t=&triangles[REF_TID(r)];
		if(t->deleted)continue;
		int s=REF_TV(r);
		int id1=t->v[(s+1)%3];
		int id2=t->v[(s+2)%3];
		if(id1==i1 || id2==i1) {// delete ?
			deleted[k]=1;
			continue;
		}
		vec3d d1 = vSubtract(vertices[id1].p, p);
		vNormalize(&d1);
		vec3d d2 = vSubtract(vertices[id2].p, p);
		vNormalize(&d2);
		if(fabs(vDot(d1, d2))>0.999) return true;
		vec3d n = vCross(d1,d2);
		vNormalize(&n);
		deleted[k]=0;
		if (n.x * t->n[0] + n.y * t->n[1] + n.z * t->n[2] < 0.2) return true;
	}
	return false;
}

/* Link condition (Dey et al. 1999): collapsing edge (i0,i1) keeps the mesh manifold only if the
   one-rings of i0 and i1 share EXACTLY the apex vertices of the faces on that edge -- two for an
   interior edge, one on a boundary.  Any other common neighbour is a thin bridge, and the
   collapse pinches it into a non-manifold edge.  Rings are small (~6), so this is a few dozen
   integer compares per candidate. */
#define RING_MAX 64
static int ring(int v, struct TTriangle triangles[], TRef refs[], struct TVertex vertices[], int *out) {
	int n = 0;
	/* more fan entries than a manifold vertex with RING_MAX neighbours can have: refuse without
	   walking them (a hub shared by 100k faces made every candidate an O(valence) scan) */
	if (vertices[v].tcount > 4 * RING_MAX) return -1;
	loopk(0,vertices[v].tcount) {
		struct TTriangle *t = &triangles[REF_TID(refs[vertices[v].tstart+k])];
		if (t->deleted) continue;
		loopj(0,3) {
			int a = t->v[j], seen = 0;
			if (a == v) continue;
			for (int m = 0; m < n; m++) if (out[m] == a) { seen = 1; break; }
			if (!seen) { if (n == RING_MAX) return -1; out[n++] = a; }
		}
	}
	return n;
}
static bool link_ok(int i0, int i1, struct TTriangle triangles[], TRef refs[], struct TVertex vertices[]) {
	int r0[RING_MAX], r1[RING_MAX], n0 = ring(i0, triangles, refs, vertices, r0), n1 = ring(i1, triangles, refs, vertices, r1);
	int common = 0, c0 = -1, c1 = -1, apex = 0, nlive = 0;
	if (n0 < 0 || n1 < 0) return false;   /* absurd valence: refuse rather than guess */
	for (int a = 0; a < n0; a++) for (int b = 0; b < n1; b++) if (r0[a] == r1[b]) {
		if (common == 0) c0 = r0[a]; else if (common == 1) c1 = r0[a];
		common++; break;
	}
	loopk(0,vertices[i0].tcount) {
		struct TTriangle *t = &triangles[REF_TID(refs[vertices[i0].tstart+k])];
		if (t->deleted) continue;
		nlive++;
		if (t->v[0]==i1 || t->v[1]==i1 || t->v[2]==i1) apex++;
	}
	if (common != apex) return false;
	if (apex == 2 && vertices[i0].border && vertices[i1].border) return false;   /* a chord: collapsing pinches the boundary loop */
	/* Dey's condition on link EDGES: faces (i0,x,y) and (i1,x,y) would become one face twice,
	   with opposite winding.  Since common == apex, for apex == 2 the only possible shared link
	   edge is (c0,c1): O(deg) instead of O(deg^2). */
	if (apex == 2) {
		bool h0 = false, h1 = false;
		loopk(0,vertices[i0].tcount) {
			struct TTriangle *t = &triangles[REF_TID(refs[vertices[i0].tstart+k])];
			if (!t->deleted && (t->v[0]==c0 || t->v[1]==c0 || t->v[2]==c0) && (t->v[0]==c1 || t->v[1]==c1 || t->v[2]==c1)) { h0 = true; break; }
		}
		if (h0) loopk(0,vertices[i1].tcount) {
			struct TTriangle *u = &triangles[REF_TID(refs[vertices[i1].tstart+k])];
			if (!u->deleted && (u->v[0]==c0 || u->v[1]==c0 || u->v[2]==c0) && (u->v[0]==c1 || u->v[1]==c1 || u->v[2]==c1)) { h1 = true; break; }
		}
		if (h1) return false;   /* h1 is only searched when h0 holds */
	} else if (apex > 2) {
		loopk(0,vertices[i0].tcount) {
			struct TTriangle *t = &triangles[REF_TID(refs[vertices[i0].tstart+k])];
			if (t->deleted || t->v[0]==i1 || t->v[1]==i1 || t->v[2]==i1) continue;
			int x = t->v[0] == i0 ? t->v[1] : t->v[0], y = t->v[2] == i0 ? t->v[1] : t->v[2];
			loopj(0,vertices[i1].tcount) {
				struct TTriangle *u = &triangles[REF_TID(refs[vertices[i1].tstart+j])];
				if (!u->deleted && (u->v[0]==x || u->v[1]==x || u->v[2]==x) && (u->v[0]==y || u->v[1]==y || u->v[2]==y)) return false;
			}
		}
	}
	if (nlive == apex) {   /* i0 has no face of its own: refuse if i1 has none either, or the component vanishes */
		int live1 = 0;
		loopk(0,vertices[i1].tcount) live1 += !triangles[REF_TID(refs[vertices[i1].tstart+k])].deleted;
		if (live1 == apex) return false;
	}
	return true;
}
/* ---- self-intersection guard -----------------------------------------------------------------
 * An edge collapse can drag a triangle through a non-adjacent sheet (thin gyri, touching folds);
 * flipped() bounds normal rotation, which does not see that.  Before accepting a collapse, the
 * new fan is tested against every live triangle sharing a grid cell with it, using Moller's
 * triangle-triangle test; a hit rejects the collapse.  The grid is rebuilt whenever update_mesh
 * compacts the triangle ids and APPENDED to whenever a fan moves in between (stale entries are
 * harmless: deleted faces are skipped, moved faces are just re-tested).  Triangles that share a
 * vertex are adjacent, not crossing, and are skipped. */
/* Cells are CSR (contiguous) at build time, so a walk is sequential; a triangle whose fan moved
   into a NEW cell goes into a small per-cell overflow list (`ohead`/`oitems`, (tri,next) pairs).
   Moves are short -- a collapse point sits within an edge of the fan, cells are several edges
   wide -- so the overflow stays small between rebuilds. */
/* A cell entry carries the triangle's box, so a walk is sequential memory and rejects most entries
   before touching anything per-triangle.  MEASURED (MNI, -q 2): 130 entries visited per query, 22
   pass the box, 6 reach a triangle test; with the box looked up per triangle the walk was three
   scattered loads per entry and the guard cost 1.9 s instead of 1.1 s. */
typedef struct { int t; float bx[6]; } XEntry;
typedef struct { int t, next; float bx[6]; } XOEntry;   /* overflow chain: next is 1-based, 0 ends */
typedef struct { double lo[3], cell, inv_cell; int g[3]; long ncell; int *start; XEntry *items; int *ohead; XOEntry *oitems; int no, ocap; int *stamp, epoch; uint8_t *dead; float *box; } XGrid;

static void xg_cells(XGrid *G, const float *bx, int c0[3], int c1[3]) {
	for (int k = 0; k < 3; k++) {
		c0[k] = mesh_clamp_cell((bx[k] - G->lo[k]) * G->inv_cell, G->g[k]);
		c1[k] = mesh_clamp_cell((bx[3 + k] - G->lo[k]) * G->inv_cell, G->g[k]);
	}
}

static void xg_free(XGrid *G) { free(G->start); free(G->items); free(G->ohead); free(G->oitems); free(G->stamp); free(G->dead); free(G->box); memset(G, 0, sizeof *G); }
static void xg_setbox(XGrid *G, struct TTriangle *T, struct TVertex *V, int t) {
	const double *a = &V[T[t].v[0]].p.x, *b = &V[T[t].v[1]].p.x, *c = &V[T[t].v[2]].p.x;
	float *bx = G->box + 6 * t;
	for (int d = 0; d < 3; d++) { bx[d] = mesh_lo_f(fmin(a[d], fmin(b[d], c[d]))); bx[3 + d] = mesh_hi_f(fmax(a[d], fmax(b[d], c[d]))); }
}

static int xg_build(XGrid *G, struct TTriangle *T, struct TVertex *V, int ntri) {
	double hi[3], elen = 0.0;
	int nlive = 0;
	memset(G, 0, sizeof *G);
	if (ntri < 1) return 1;
	G->box = (float *)malloc((size_t)ntri * 6 * sizeof(float));   /* per-triangle AABB, so the walk never touches vertices */
	if (!G->box) return 1;
	G->lo[0] = hi[0] = V[T[0].v[0]].p.x; G->lo[1] = hi[1] = V[T[0].v[0]].p.y; G->lo[2] = hi[2] = V[T[0].v[0]].p.z;
	for (int t = 0; t < ntri; t++) {
		if (T[t].deleted) continue;
		nlive++;
		const double *a = &V[T[t].v[0]].p.x, *b = &V[T[t].v[1]].p.x, *c = &V[T[t].v[2]].p.x;
		float *bx = G->box + 6 * t;
		for (int d = 0; d < 3; d++) {
			if (!(fabs(a[d]) <= DBL_MAX) || !(fabs(b[d]) <= DBL_MAX) || !(fabs(c[d]) <= DBL_MAX)) { xg_free(G); return 1; }
			double mn = fmin(a[d], fmin(b[d], c[d])), mx = fmax(a[d], fmax(b[d], c[d]));
			if (mn < G->lo[d]) G->lo[d] = mn;
			if (mx > hi[d]) hi[d] = mx;
			bx[d] = mesh_lo_f(mn);
			bx[3 + d] = mesh_hi_f(mx);
		}
		if ((nlive & 7) == 1) {
			vec3d e = vSubtract(V[T[t].v[1]].p, V[T[t].v[0]].p);
			elen += sqrt(vDot(e, e));
		}
	}
	int nsamp = (nlive + 7) >> 3;
	G->cell = nsamp ? 3.0 * elen / nsamp : 1.0;
	if (!(G->cell > 0.0)) G->cell = 1.0;
	for (int k = 0; k < 3; k++) { double c = (hi[k] - G->lo[k]) / 256 + 1e-9; if (c > G->cell) G->cell = c; }
	G->inv_cell = 1.0 / G->cell;
	for (int k = 0; k < 3; k++) G->g[k] = (int)((hi[k] - G->lo[k]) * G->inv_cell) + 1;
	G->ncell = (long)G->g[0] * G->g[1] * G->g[2];
	G->start = (int *)calloc((size_t)G->ncell + 1, sizeof(int));
	G->ohead = (int *)calloc((size_t)G->ncell, sizeof(int));
	G->stamp = (int *)calloc((size_t)ntri, sizeof(int));
	G->dead = (uint8_t *)calloc((size_t)ntri, 1);   /* memo of T[u].deleted, so a dead entry costs one byte load */
	G->ocap = 1 << 16;
	G->oitems = (XOEntry *)malloc((size_t)G->ocap * sizeof(XOEntry));
	if (!G->start || !G->ohead || !G->stamp || !G->dead || !G->oitems) { xg_free(G); return 1; }
	{	long long total = 0;
		for (int t = 0; t < ntri; t++) {
			int c0[3], c1[3];
			if (T[t].deleted) { G->dead[t] = 1; continue; }
			xg_cells(G, G->box + 6 * t, c0, c1);
			total += (long long)(c1[0] - c0[0] + 1) * (c1[1] - c0[1] + 1) * (c1[2] - c0[2] + 1);
			if (total > MESH_GRID_MAX(XEntry)) { xg_free(G); return 1; }   /* only a hostile mesh: faces spanning the whole grid */
			for (int z = c0[2]; z <= c1[2]; z++) for (int y = c0[1]; y <= c1[1]; y++) for (int x = c0[0]; x <= c1[0]; x++)
				G->start[1 + x + (long)G->g[0] * (y + (long)G->g[1] * z)]++;
		}
	}
	if (mesh_grid_crowded(G->start, G->ncell, ntri)) { xg_free(G); return 1; }   /* every collapse walks its cells: run unguarded */
	for (long c = 0; c < G->ncell; c++) G->start[c + 1] += G->start[c];
	G->items = (XEntry *)malloc((size_t)G->start[G->ncell] * sizeof(XEntry));
	if (!G->items) { xg_free(G); return 1; }
	/* reuse zeroed G->ohead as temporary per-cell fill cursor, avoiding an extra ncell-int allocation */
	{	int *fill = G->ohead;
		for (int t = 0; t < ntri; t++) {
			int c0[3], c1[3];
			const float *bx = G->box + 6 * t;
			if (T[t].deleted) continue;
			xg_cells(G, bx, c0, c1);
			for (int z = c0[2]; z <= c1[2]; z++) for (int y = c0[1]; y <= c1[1]; y++) for (int x = c0[0]; x <= c1[0]; x++) {
				long c = x + (long)G->g[0] * (y + (long)G->g[1] * z);
				XEntry *e = &G->items[G->start[c] + fill[c]++];
				e->t = t; memcpy(e->bx, bx, sizeof e->bx);
			}
		}
		memset(G->ohead, 0, (size_t)G->ncell * sizeof(int));
	}
	return 0;
}

/* Is triangle t registered in cell c?  If so refresh its entry's box (the triangle moved) and
   return 1.  Checks the CSR run and the overflow chain. */
static int xg_refresh(XGrid *G, long c, int t, const float *bx) {
	for (int i = G->start[c]; i < G->start[c + 1]; i++) if (G->items[i].t == t) { memcpy(G->items[i].bx, bx, 6 * sizeof(float)); return 1; }
	for (int it = G->ohead[c]; it; it = G->oitems[it - 1].next) if (G->oitems[it - 1].t == t) { memcpy(G->oitems[it - 1].bx, bx, 6 * sizeof(float)); return 1; }
	return 0;
}

/* Would collapsing i1 into i0 at position p make any fan triangle cross a non-adjacent one?
   One grid walk per COLLAPSE over the box that bounds the whole moved fan, collecting candidates
   into `cand`; then every new fan face is tested against that short list.  Walking per fan face
   instead cost 100M list visits for 2.8M real tests on the MNI mesh. */
#define XG_MAXCAND 4096
static bool xg_crosses(XGrid *G, struct TTriangle *T, struct TVertex *V, TRef *refs, int i0, int i1, vec3d p, int *candv, float *cbox) {
	int ids[2] = { i0, i1 }, ncand = 0, c0[3], c1[3], nf = 0;
	int fv[2 * 4 * RING_MAX][3];   /* fv[a][0] is always i0 (position p), fv[a][1..2] are ring verts */
	vec3d fq[2 * 4 * RING_MAX][3], fn[2 * 4 * RING_MAX];
	float fbox[2 * 4 * RING_MAX][6];
	double bl[3] = { p.x, p.y, p.z }, bh[3] = { p.x, p.y, p.z };
	/* build the moved fan (rotated so v[0]==i0), AABBs, plane normals, and combined AABB in one pass */
	for (int s = 0; s < 2; s++) loopk(0,V[ids[s]].tcount) {
		TRef r = refs[V[ids[s]].tstart+k];
		struct TTriangle *t = &T[REF_TID(r)];
		if (t->deleted) continue;
		int tv = REF_TV(r);
		int v1 = t->v[(tv + 1) % 3], v2 = t->v[(tv + 2) % 3];
		if (v1 == i0 || v1 == i1 || v2 == i0 || v2 == i1) continue;   /* the two faces being deleted */
		fv[nf][0] = i0; fv[nf][1] = v1; fv[nf][2] = v2;
		fq[nf][0] = p; fq[nf][1] = V[v1].p; fq[nf][2] = V[v2].p;
		const double *a = &fq[nf][0].x, *b = &fq[nf][1].x, *c = &fq[nf][2].x;
		for (int d = 0; d < 3; d++) {
			double lo = fmin(a[d], fmin(b[d], c[d])), hi = fmax(a[d], fmax(b[d], c[d]));
			if (lo < bl[d]) bl[d] = lo;
			if (hi > bh[d]) bh[d] = hi;
			fbox[nf][d] = mesh_lo_f(lo);
			fbox[nf][3 + d] = mesh_hi_f(hi);
		}
		fn[nf] = vCross(vSubtract(fq[nf][1], p), vSubtract(fq[nf][2], p));
		nf++;
	}
	/* the moved fan against itself: its faces share p and may cross away from it */
	for (int a = 0; a < nf; a++) for (int b = a + 1; b < nf; b++) {
		int a1 = fv[a][1], a2 = fv[a][2], b1 = fv[b][1], b2 = fv[b][2];
		if (a1 == b1 || a1 == b2 || a2 == b1 || a2 == b2) continue;   /* share an edge */
		const float *fa = fbox[a], *fb = fbox[b];
		if ((fb[3] < fa[0]) | (fb[0] > fa[3]) | (fb[4] < fa[1]) | (fb[1] > fa[4]) | (fb[5] < fa[2]) | (fb[2] > fa[5])) continue;
		if (mesh_shared_cross(&p.x, &fq[a][1].x, &fq[a][2].x, &fq[b][1].x, &fq[b][2].x, &fn[a].x)) return true;
	}
	float fbl[3] = { mesh_lo_f(bl[0]), mesh_lo_f(bl[1]), mesh_lo_f(bl[2]) };
	float fbh[3] = { mesh_hi_f(bh[0]), mesh_hi_f(bh[1]), mesh_hi_f(bh[2]) };
	{	float fb[6] = { fbl[0], fbl[1], fbl[2], fbh[0], fbh[1], fbh[2] };
		xg_cells(G, fb, c0, c1);
	}
	G->epoch++;
	for (int z = c0[2]; z <= c1[2]; z++) for (int y = c0[1]; y <= c1[1]; y++) for (int x = c0[0]; x <= c1[0]; x++) {
		long c = x + (long)G->g[0] * (y + (long)G->g[1] * z);
		int i = G->start[c], it = G->ohead[c];
		for (;;) {
			int u;
			struct TTriangle *tu;
			const float *ebx, *bx;
			if (i < G->start[c + 1]) { ebx = G->items[i].bx; u = G->items[i++].t; }
			else if (it) { ebx = G->oitems[it - 1].bx; u = G->oitems[it - 1].t; it = G->oitems[it - 1].next; }
			else break;
			if ((ebx[3] < fbl[0]) | (ebx[0] > fbh[0]) | (ebx[4] < fbl[1]) | (ebx[1] > fbh[1]) | (ebx[5] < fbl[2]) | (ebx[2] > fbh[2])) continue;
			if (G->dead[u] || G->stamp[u] == G->epoch) continue;
			G->stamp[u] = G->epoch;
			bx = G->box + 6 * u;
			if ((bx[3] < fbl[0]) | (bx[0] > fbh[0]) | (bx[4] < fbl[1]) | (bx[1] > fbh[1]) | (bx[5] < fbl[2]) | (bx[2] > fbh[2])) continue;
			tu = &T[u];
			if (tu->v[0]==i0 || tu->v[1]==i0 || tu->v[2]==i0 || tu->v[0]==i1 || tu->v[1]==i1 || tu->v[2]==i1) continue;   /* the fan itself */
			if (ncand == XG_MAXCAND) return true;   /* absurdly dense: refuse the collapse rather than miss one */
			memcpy(cbox + 6 * ncand, bx, 6 * sizeof(float));
			candv[3 * ncand] = tu->v[0]; candv[3 * ncand + 1] = tu->v[1]; candv[3 * ncand + 2] = tu->v[2];
			ncand++;
		}
	}
	if (!ncand) return false;
	for (int a = 0; a < nf; a++) {
		const float *fl = fbox[a], *fh = fbox[a] + 3;
		const vec3d n1 = fn[a];
		const int *va = fv[a];
		const int r1 = va[1], r2 = va[2];
		const double *pa[3] = { &fq[a][0].x, &fq[a][1].x, &fq[a][2].x };
		for (int n = 0; n < ncand; n++) {
			const float *cb = cbox + 6 * n;
			if ((cb[3] < fl[0]) | (cb[0] > fh[0]) | (cb[4] < fl[1]) | (cb[1] > fh[1]) | (cb[5] < fl[2]) | (cb[2] > fh[2])) continue;
			const int *vb = candv + 3 * n;
			int ns = 0, sa = 0, sb = 0;
			for (int q1 = 0; q1 < 3; q1++) {
				if (vb[q1] == r1) { ns++; sa = 1; sb = q1; }
				else if (vb[q1] == r2) { ns++; sa = 2; sb = q1; }
			}
			if (ns > 1) continue;
			const vec3d u0 = V[vb[0]].p, u1 = V[vb[1]].p, u2 = V[vb[2]].p;
			if (ns == 0) {
				if (mesh_tri_tri(pa[0], pa[1], pa[2], &u0.x, &u1.x, &u2.x)) return true;
			} else if (mesh_shared_cross(pa[sa], pa[(sa + 1) % 3], pa[(sa + 2) % 3], &V[vb[(sb + 1) % 3]].p.x, &V[vb[(sb + 2) % 3]].p.x, &n1.x)) return true;
		}
	}
	return false;
}

/* After a collapse the fan around i0 moved: register its faces in any cell they now cover and
   were not in before. */
static int xg_moved(XGrid *G, struct TTriangle *T, struct TVertex *V, TRef *refs, int i0) {
	loopk(0,V[i0].tcount) {
		int tid = REF_TID(refs[V[i0].tstart+k]), c0[3], c1[3];
		struct TTriangle *t = &T[tid];
		if (t->deleted) continue;
		const float *bx = G->box + 6 * tid;
		xg_setbox(G, T, V, tid);
		xg_cells(G, bx, c0, c1);
		for (int z = c0[2]; z <= c1[2]; z++) for (int y = c0[1]; y <= c1[1]; y++) for (int x = c0[0]; x <= c1[0]; x++) {
			long c = x + (long)G->g[0] * (y + (long)G->g[1] * z);
			XOEntry *o;
			if (xg_refresh(G, c, tid, bx)) continue;
			if (G->no == G->ocap) {
				XOEntry *grown = (XOEntry *)realloc(G->oitems, (size_t)G->ocap * 2 * sizeof(XOEntry));
				if (!grown) return 1;
				G->oitems = grown; G->ocap *= 2;
			}
			o = &G->oitems[G->no]; o->t = tid; o->next = G->ohead[c]; memcpy(o->bx, bx, sizeof o->bx); G->ohead[c] = ++G->no;
		}
	}
	return 0;
}

void laplacian_smooth(vec3d *restrict verts, vec3i *restrict tris, int nvert, int ntri) {
	vec3d* sum = (vec3d*) mesh_calloc(nvert, sizeof(vec3d));
	int* num = (int*) mesh_calloc(nvert, sizeof(int));
	loopi(0, ntri) {
		//each point of a triangle has two neighbors:
		int p0 = tris[i].x;
		int p1 = tris[i].y;
		int p2 = tris[i].z;
		num[p0] += 2;
		sum[p0] = vSum(sum[p0], vSum(verts[p1], verts[p2]));
		num[p1] += 2;
		sum[p1] = vSum(sum[p1], vSum(verts[p0], verts[p2]));
		num[p2] += 2;
		sum[p2] = vSum(sum[p2], vSum(verts[p0], verts[p1]));
	}
	loopi(0, nvert) { //mean location of neighbors
		if (num[i] <= 0) continue;
		verts[i].x = sum[i].x / num[i];
		verts[i].y = sum[i].y / num[i];
		verts[i].z = sum[i].z / num[i];
	}
	free(sum);
	free(num);
}

static vec3d face_normal(const vec3d *p, vec3i t) { return vCross(vSubtract(p[t.y], p[t.x]), vSubtract(p[t.z], p[t.x])); }

/* One smoothing step moved every vertex; put back any whose fan folded (a face normal reversed)
   or now crosses a face it does not touch.  A reverted vertex beside moved neighbours can expose
   a new crossing, so repeat; the reverted set only grows, so it ends (MEASURED: 1-2 passes).
   A displacement gate was tried and rejected: crossings come from sub-edge moves where two sheets
   are close, indistinguishable from the bulk. */
static int smooth_revert(vec3d *p, const vec3d *prev, vec3i *tris, int nvert, int ntri) {   /* 0, or -1 when the scan cannot run */
	uint8_t *hit = (uint8_t *)malloc((size_t)ntri), *back = (uint8_t *)calloc((size_t)nvert, 1);
	int changed = 1;
	if (!hit || !back) { free(hit); free(back); return -1; }
	while (changed) {
		/* rescan every pass: a face with one reverted and two moved vertices is a geometry neither
		   mesh had, and a fold between ADJACENT faces is invisible to the crossing test */
		if (mesh_self_intersections(tris, p, ntri, nvert, hit) < 0) { free(hit); free(back); return -1; }
		loopi(0,ntri) if (vDot(face_normal(p, tris[i]), face_normal(prev, tris[i])) <= 0.0) hit[i] = 1;
		changed = 0;
		loopi(0,ntri) if (hit[i]) {
			int v[3] = { tris[i].x, tris[i].y, tris[i].z };
			loopk(0,3) if (!back[v[k]]) { back[v[k]] = 1; p[v[k]] = prev[v[k]]; changed = 1; }
		}
	}
	free(hit); free(back);
	return 0;
}

/* Border vertices (an edge with one face), as a byte per vertex.
   Lightweight CSR scan without allocating quadrics/normals/errors (~12x less RAM than update_mesh). */
static uint8_t *mesh_border(vec3i *tris, int nvert, int ntri) {
	uint8_t *border = (uint8_t *)mesh_calloc(nvert, 1);
	int *tstart = (int *)mesh_calloc(nvert + 1, sizeof(int));
	int *vtris = (int *)mesh_malloc((size_t)ntri * 3, sizeof(int));
	int *vids = (int *)mesh_malloc(nvert, sizeof(int));
	int *vcount = (int *)mesh_calloc(nvert, sizeof(int));
	loopi(0, ntri) { tstart[tris[i].x + 1]++; tstart[tris[i].y + 1]++; tstart[tris[i].z + 1]++; }
	loopi(0, nvert) tstart[i + 1] += tstart[i];
	loopi(0, ntri) {
		int a = tris[i].x, b = tris[i].y, c = tris[i].z;
		vtris[tstart[a] + vcount[a]++] = i;
		vtris[tstart[b] + vcount[b]++] = i;
		vtris[tstart[c] + vcount[c]++] = i;
	}
	memset(vcount, 0, (size_t)nvert * sizeof(int));
	loopi(0, nvert) {
		int nv = 0;
		for (int j = tstart[i]; j < tstart[i + 1]; j++) {
			vec3i t = tris[vtris[j]];
			int ids[3] = { t.x, t.y, t.z };
			loopk(0, 3) if (vcount[ids[k]]++ == 0) vids[nv++] = ids[k];
		}
		loopj(0, nv) {
			if (vcount[vids[j]] == 1) border[vids[j]] = 1;
			vcount[vids[j]] = 0;
		}
	}
	free(vcount); free(vids); free(vtris); free(tstart);
	return border;
}

void laplacian_smoothHC(vec3d *verts, vec3i *tris, int nvert, int ntri, double alpha, double beta, int iter, bool lockEdges, bool guard) {
	// Laplacian smooth with Humphrey’s Classes to preserve volume: https://doi.org/10.1111/1467-8659.00334
	//  trimesh.smoothing.filter_humphrey(mesh, alpha=0.1, beta=0.5, iterations=10) https://trimsh.org/trimesh.smoothing.html
	double alpha1 = 1.0 - alpha;
	double beta1 = 1.0 - beta;
	vec3d* p = (vec3d*) mesh_malloc(nvert, sizeof(vec3d));
	vec3d* q = (vec3d*) mesh_malloc(nvert, sizeof(vec3d));
	vec3d* b = (vec3d*) mesh_malloc(nvert, sizeof(vec3d));
	vec3d* prev = guard ? (vec3d*) mesh_malloc(nvert, sizeof(vec3d)) : NULL;
	/* Locked border vertices are pinned INSIDE every iteration, so their neighbours smooth against
	   the position that ships and the guard checks the geometry that ships.  (Snapping them back
	   only at the end let a fold along a clipped boundary through the guard.) */
	uint8_t *border = lockEdges ? mesh_border(tris, nvert, ntri) : NULL;
	memcpy(p, verts, nvert * sizeof(vec3d)); //dst,src,n
	loopj(0,iter) {
		memcpy(q, p, nvert * sizeof(vec3d)); //dst,src,n
		if (prev) memcpy(prev, p, nvert * sizeof(vec3d));
		laplacian_smooth(p, tris, nvert, ntri);
		loopi(0,nvert)
			b[i] = vSubtract(p[i], vSum(vMult(verts[i], alpha), vMult(q[i], alpha1)));
		memcpy(q, b, nvert * sizeof(vec3d));
		laplacian_smooth(q, tris, nvert, ntri);
		loopi(0,nvert)
			p[i] = vSubtract(p[i], vSum(vMult(b[i], beta), vMult(q[i], beta1)));
		if (border) loopi(0,nvert) if (border[i]) p[i] = verts[i];
		if (prev && smooth_revert(p, prev, tris, nvert, ntri) < 0) {
			fprintf(stderr, "smooth: the intersection guard cannot run (no memory, or a non-finite coordinate); continuing unguarded\n");
			free(prev); prev = NULL;
		}
	}
	memcpy(verts, p, nvert * sizeof(vec3d));
	free(q); free(b); free(prev); free(border); free(p);
}

void quadric_simplify_mesh(vec3d **vs, vec3i **ts, int* nvert, int *ntri, int target_count, double aggressiveness, bool verbose, bool finishLossless) {
	// init: load vertices
	vec3d *verts = *vs;
	struct TVertex* vertices = (struct TVertex*) mesh_malloc(*nvert, sizeof(struct TVertex));
	loopi(0,*nvert)
		vertices[i].p = verts[i];
	free(*vs);
	//init: load triangle faces
	vec3i *tris = *ts;
	struct TTriangle* triangles = (struct TTriangle*) mesh_calloc(*ntri, sizeof(struct TTriangle));
	loopi(0,*ntri) {
		triangles[i].v[0] = tris[i].x;
		triangles[i].v[1] = tris[i].y;
		triangles[i].v[2] = tris[i].z;
	}
	free(*ts);
	int nref = 0;
	int refcap = *ntri * 6;   /* each collapse appends the merged fan; update_mesh compacts every 5th lossy iteration, every lossless one */
	TRef* refs = (TRef*) mesh_malloc(refcap, sizeof(TRef));
	bool deleted0[4 * RING_MAX], deleted1[4 * RING_MAX];   /* link_ok caps tcount at 4*RING_MAX before flipped() runs */
	XGrid xgrid; memset(&xgrid, 0, sizeof xgrid);
	int *xcand = (int *)malloc(XG_MAXCAND * 3 * sizeof(int));
	float *xcbox = (float *)malloc(XG_MAXCAND * 6 * sizeof(float));
	/* The self-intersection guard is a broad-phase walk per collapse, for a handful of rejected
	   collapses (MNI at r=0.2: 11 self-intersecting triangles without it, 0 with it).  It rides the
	   "best" quality level (finishLossless), which is the default; -q 1 drops it for speed. */
	bool guardCrossings = finishLossless && xcand && xcbox;   /* no scratch: run unguarded */
	bool guardWarned = false;
	// main iteration loop
	int deleted_triangles=0;
	int vertex_count = *nvert;
	int triangle_count=*ntri;
	int ntriOK = triangle_count;
	int max_iter = 100;
	bool lossy = true;
	double threshold = DBL_EPSILON, scale;
	{	/* The threshold schedule is a quadric error (length^2); Simplify.h's constants assume
		   unit-scale models.  Scaled by the mean edge length squared it is unit-invariant --
		   MEASURED: the MNI mesh in microns stopped at 1045008 of a 226336-face target at -q 2. */
		double e = 0.0;
		loopi(0, ntriOK) { vec3d d = vSubtract(vertices[triangles[i].v[1]].p, vertices[triangles[i].v[0]].p); e += sqrt(vDot(d, d)); }
		e = ntriOK ? e / ntriOK : 1.0;
		scale = (e > 0.0) ? e * e : 1.0;
	}
	if (target_count >= ntriOK) {
		lossy = false;
		max_iter = 1000;
	}
	int iterationStartCount = 0;
	for (int iteration = 0; iteration < max_iter; iteration ++) {
		if ((lossy) && ((triangle_count-deleted_triangles)<=target_count)) {
			if (!finishLossless) break;
			lossy = false;
			threshold = DBL_EPSILON;
			max_iter = 1000;
		}
		{	/* update_mesh COMPACTS triangle ids, which the intersection grid stores, so the
			   grid is rebuilt whenever it runs: cheap (one pass) beside the collapse loop. */
			bool updated = false;
			if (lossy) {
				//lossy: update mesh once in a while
				if(iteration%5==0) { update_mesh(iteration, triangles, vertices, refs, &nref, &ntriOK, &vertex_count); updated = true; }
				threshold = scale*0.000000001*pow((double)(iteration+3.0), aggressiveness);
			} else {
				if (iterationStartCount == (triangle_count-deleted_triangles)) break;
				//lossless: update mesh constantly
				update_mesh(iteration, triangles, vertices, refs, &nref, &ntriOK, &vertex_count); updated = true;
			}
			if (guardCrossings && updated) {
				xg_free(&xgrid);
				if (xg_build(&xgrid, triangles, vertices, ntriOK) && ntriOK > 0 && !guardWarned) {   /* frees itself on failure: unguarded until the next rebuild */
					fprintf(stderr, "simplify: the intersection guard cannot run (no memory, a non-finite coordinate, or faces piled into one cell); continuing unguarded\n");
					guardWarned = true;
				}
			}
		}
		iterationStartCount = triangle_count-deleted_triangles;
		// clear dirty flag
		loopi(0,ntriOK)
			triangles[i].dirty=0;
		//
		// All triangles with edges below the threshold will be removed
		//
		// The following numbers works well for most models.
		// If it does not, try to adjust the 3 parameters
		//
		// target number of triangles reached ? Then break
		if ((verbose) && (iteration%5==0))
			printf(" iteration %d - triangles %d threshold %g\n",iteration,triangle_count-deleted_triangles, threshold);
		// remove vertices & mark deleted triangles
		loopi(0,ntriOK) {
			struct TTriangle *t=&triangles[i];
			if(t->err[3]>threshold) continue;
			if(t->deleted) continue;
			if(t->dirty) continue;
			loopj(0,3)if(t->err[j]<threshold) {
				int i0=t->v[j];
				struct TVertex *v0 = &vertices[i0];
				int i1=t->v[(j+1)%3];
				struct TVertex *v1 = &vertices[i1];
				if(v0->border != v1->border)  continue;
				/* refs is a fixed buffer: a fan wider than the slack (valence ~70 on 140 faces) overran
				   it and opened a hole.  Defer the collapse to after the next compaction instead. */
				if(nref + v0->tcount + v1->tcount > refcap) continue;
				// Compute vertex to collapse to
				vec3d p;
				calculate_error(i0,i1,&p, vertices);
				if( !link_ok(i0,i1,triangles,refs,vertices) ) continue;
				if( flipped(p,i1,v0,deleted0, triangles, refs, vertices) ) continue;
				if( flipped(p,i0,v1,deleted1, triangles, refs, vertices) ) continue;
				if( xgrid.start && xg_crosses(&xgrid, triangles, vertices, refs, i0, i1, p, xcand, xcbox) ) continue;
				// not flipped, so remove edge
				v0->p=p;
				symMatAdd(v0->q, v1->q, v0->q); //v0.q=v1.q+v0.q;
				int tstart=nref;
				update_triangles(i0,v0,deleted0,&deleted_triangles, triangles, refs, vertices, &nref, xgrid.dead);
				update_triangles(i0,v1,deleted1,&deleted_triangles, triangles, refs, vertices, &nref, xgrid.dead);
				int tcount=nref-tstart;
				if(tcount<=v0->tcount) {
					// save ram
						if(tcount)memcpy(&refs[v0->tstart],&refs[tstart],tcount*sizeof(TRef));
				}
				else
					// append
					v0->tstart=tstart;
				v0->tcount=tcount;
				if (xgrid.start && xg_moved(&xgrid, triangles, vertices, refs, i0)) xg_free(&xgrid);   /* OOM: run unguarded */
				break;
			}
			// done?
			//if(triangle_count-deleted_triangles<=target_count) threshold = DBL_EPSILON;
			if((lossy) && ((triangle_count-deleted_triangles)<=target_count)) break;
		} //for each triangle
	} //for each iteration
	free(refs);
	triangle_count = ntriOK;
	// clean up mesh
	xg_free(&xgrid); free(xcand); free(xcbox);
	compact_mesh(triangles, vertices, &triangle_count, &vertex_count);
	*ntri = triangle_count;
	*ts= (vec3i *) mesh_malloc(*ntri, sizeof(vec3i));
	tris = *ts;
	loopi(0,*ntri)
		tris[i] = (vec3i){ .x = triangles[i].v[0], .y = triangles[i].v[1], .z = triangles[i].v[2]};
	*nvert = vertex_count;
	*vs = (vec3d *) mesh_malloc(*nvert, sizeof(vec3d));
	verts = *vs;
	loopi(0,*nvert)
		verts[i] = (vec3d){ .x = vertices[i].p.x, .y = vertices[i].p.y, .z = vertices[i].p.z};
	free(triangles);
	free(vertices);
} //quadric_simplify_mesh()

void mesh_simplify(vec3d **vs, vec3i **ts, int *nvert, int *ntri, int target_count, int quality, int engine, bool verbose) {
	double aggressiveness = quality == 0 ? 8.0 : quality == 2 ? 5.0 : 7.0;   /* Simplify.h's default is 7 */
	#ifdef HAVE_QUADRIC2
	if (engine) { quadric2_simplify_mesh(vs, ts, nvert, ntri, target_count, verbose, quality > 1); return; }
	#endif
	(void)engine;
	quadric_simplify_mesh(vs, ts, nvert, ntri, target_count, aggressiveness, verbose, quality > 1);
}
