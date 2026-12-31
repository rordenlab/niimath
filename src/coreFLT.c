#ifdef DT32
#define flt float
#define DT_CALC DT_FLOAT32
#define epsilon FLT_EPSILON
#else
#define flt double
#define DT_CALC DT_FLOAT64
#define epsilon DBL_EPSILON
#endif

#ifdef _MSC_VER
#ifdef _M_X64
#define __x86_64__
#endif
#endif

// #include <float.h>
#include "core.h"
#ifdef DT32
#include "core32.h"
#define NIFTI_SMOOTH_GAUSS_TYPED nifti_smooth_gauss_f32
#define FLT_EXP expf
#else
#include "core64.h"
#define NIFTI_SMOOTH_GAUSS_TYPED nifti_smooth_gauss_f64
#define FLT_EXP exp
#endif
#include "print.h"
#ifdef USING_TIMERS
#include <time.h>
#endif
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#if defined(_OPENMP)
#include <omp.h>
#endif

// Explicit SIMD (Intel intrinsics) is used only on x86_64. On ARM/WASM the scalar
// fallbacks are used: clang -O3 auto-vectorizes them to NEON just as fast (these ops
// are memory-bandwidth bound), so we no longer ship the large sse2neon.h shim.
#ifdef __x86_64__
#define SIMD
#endif
#define xmemcpy memcpy
#define staticx static
#include "nifti_io.h"

#ifdef EMSCRIPTEN
#undef SIMD
#endif

#ifdef SIMD // explicitly vectorize (SSE/AVX); x86_64 only
#ifdef DT32
#define kSSE32 4 // 128-bit SSE handles 4 32-bit floats per instruction
#else
#define kSSE64 2 // 128-bit SSE handles 2 64-bit floats per instruction
#endif
#endif

#ifdef __x86_64__
#include <immintrin.h>
#endif

#ifdef HAVE_BMP
#include "bmp.h"
#endif
#ifdef NII2MESH
#include "bwlabel.h"
#include "fdr.h"
#endif
#ifdef HAVE_TENSOR
#include "tensor.h"
#endif
#ifdef HAVE_CONFORM
#include "conform.h"
#endif

#include "unifize.h"
#ifdef HAVE_ALLINEATE
#include "allineate.h"
#include "coreg_fast.h"
#include "reface.h"
#ifdef HAVE_QWARP
#include "qwarp.h"
#endif
#endif
#ifdef HAVE_ROMEO
#include "romeo.h" // MIT port of ROMEO.jl phase unwrapping (compiled strict-FP as romeo.o)
#endif
#ifdef HAVE_MEDIC
#include "medic.h" // MEDIC multi-echo distortion correction (--medic, -unwarp)
#endif
#ifdef HAVE_MOCO
#include "moco.h" // rigid-body motion correction (-moco)
#include "resample.h" // one-shot resampling (-resample)
#include "confounds.h" // fMRIPrep confounds (-confounds)
#endif
#ifdef HAVE_N4
#include "n4/n4.h" // N4 bias-field correction (-n4; Apache-2.0, see n4/NOTICE)
#endif
#ifdef HAVE_STC
#include "stc.h" // slice-time correction (-stc)
#endif
#ifdef HAVE_FMAP
#include "fmap.h" // B0 fieldmap EPI distortion correction (-fugue)
#endif
#ifdef HAVE_SKULLSTRIP
// Guarded by HAVE_SKULLSTRIP ALONE. It once sat nested inside another feature's #ifdef, which
// made the combination that disabled the outer feature fail to compile; keep this include and
// the -skullstrip dispatch keyed to the same single flag.
#include "skullstrip.h" // AFNI-style surface skull stripping (-skullstrip)
#endif
#ifdef HAVE_REFILL
#include "refill.h" // REFILL dynamic distortion correction (-refill-gefm/-epifm/-centre/-unwarp)
#endif
#ifdef HAVE_CALC
#include "calc.h" // minccalc-style expression math (-calc, --calc)
#endif
#ifdef HAVE_GPL
#include "GPL/spmcoreg_niimath.h" // optional GPL spm_coreg module (niimath_gpl)
#endif

/* Defined near the dispatcher, after the exact huge-safe operation table. Earlier helpers that
   load auxiliary images use the same admission policy through this forward declaration. */
static int nii_admit_image_for_op(const nifti_image *nim, const char *op, int expands_rgb,
								  const char *name);
static int nii_admit_file_before_load(const char *fin, const char *first_op, int expands_rgb);
static int nii_reject_oversize_aux(const char *fin, const char *label);
#include <stdbool.h>
// #define TFCE //formerly we used Christian Gaser's tfce, new bespoke code handles connectivity
// #ifdef TFCE //we now use in-built tfce function
//	#include "tfce_pthread.h"
// #endif

#ifdef SIMD
#ifdef DT32
staticx void nifti_sqrt(flt *v, size_t n) {
	flt *vin = v;
	// #pragma omp parallel for
	for (size_t i = 0; i + kSSE32 <= n; i += kSSE32) {
		__m128 v4 = _mm_loadu_ps(vin);
		__m128 ma = _mm_sqrt_ps(v4);
		_mm_storeu_ps(vin, ma);
		vin += kSSE32;
	}
	int tail = (n % kSSE32);
	while (tail > 0) {
		v[n - tail] = sqrt(v[n - tail]);
		tail--;
	}
} // nifti_sqrt()

staticx void nifti_mul(flt *v, size_t n, flt slope1) {
	flt *vin = v;
	__m128 slope = _mm_set1_ps(slope1);
	// #pragma omp parallel for
	for (size_t i = 0; i + kSSE32 <= n; i += kSSE32) {
		__m128 v4 = _mm_loadu_ps(vin);
		__m128 m = _mm_mul_ps(v4, slope);
		_mm_storeu_ps(vin, m);
		vin += kSSE32;
	}
	int tail = (n % kSSE32);
	while (tail > 0) {
		v[n - tail] *= slope1;
		tail--;
	}
} // nifti_mul()

staticx void nifti_add(flt *v, int64_t n, flt intercept1) {
	// add, out = in + intercept
	if (intercept1 == 0.0f)
		return;
	flt *vin = v;
	__m128 intercept = _mm_set1_ps(intercept1);
	// #pragma omp parallel for
	for (int64_t i = 0; i + kSSE32 <= n; i += kSSE32) {
		__m128 v4 = _mm_loadu_ps(vin);
		__m128 ma = _mm_add_ps(v4, intercept);
		_mm_storeu_ps(vin, ma);
		vin += kSSE32;
	}
	int tail = (n % kSSE32);
	while (tail > 0) {
		v[n - tail] = v[n - tail] + intercept1;
		tail--;
	}
} // nifti_add()

staticx void nifti_fma(flt *v, int64_t n, flt slope1, flt intercept1) {
	// multiply+add, out = in * slope + intercept
	if ((slope1 == 1.0f) && (intercept1 == 0.0f))
		return;
	flt *vin = v;
	__m128 intercept = _mm_set1_ps(intercept1);
	__m128 slope = _mm_set1_ps(slope1);
	// #pragma omp parallel for
	for (int64_t i = 0; i + kSSE32 <= n; i += kSSE32) {
		__m128 v4 = _mm_loadu_ps(vin);
		__m128 m = _mm_mul_ps(v4, slope);
		__m128 ma = _mm_add_ps(m, intercept);
		_mm_storeu_ps(vin, ma);
		vin += kSSE32;
	}
	int tail = (n % kSSE32);
	while (tail > 0) {
		v[n - tail] = (v[n - tail] * slope1) + intercept1;
		tail--;
	}
} // nifti_fma()

#else // if SIMD32 else SIMD64

staticx void nifti_sqrt(flt *v, size_t n) {
	flt *vin = v;
	// #pragma omp parallel for
	for (size_t i = 0; i + kSSE64 <= n; i += kSSE64) {
		__m128d v2 = _mm_loadu_pd(vin);
		__m128d ma = _mm_sqrt_pd(v2);
		_mm_storeu_pd(vin, ma);
		vin += kSSE64;
	}
	int tail = (n % kSSE64);
	while (tail > 0) {
		v[n - tail] = sqrt(v[n - tail]);
		tail--;
	}
} // nifti_sqrt()

staticx void nifti_mul(flt *v, size_t n, flt slope1) {
	flt *vin = v;
	__m128d slope = _mm_set1_pd(slope1);
	// #pragma omp parallel for
	for (size_t i = 0; i + kSSE64 <= n; i += kSSE64) {
		__m128d v2 = _mm_loadu_pd(vin);
		__m128d m = _mm_mul_pd(v2, slope);
		_mm_storeu_pd(vin, m);
		vin += kSSE64;
	}
	int tail = (n % kSSE64);
	while (tail > 0) {
		v[n - tail] *= slope1;
		tail--;
	}
} // nifti_mul()

staticx void nifti_add(flt *v, int64_t n, flt intercept1) {
	// add, out = in + intercept
	if (intercept1 == 0.0f)
		return;
	flt *vin = v;
	__m128d intercept = _mm_set1_pd(intercept1);
	// #pragma omp parallel for
	for (int64_t i = 0; i + kSSE64 <= n; i += kSSE64) {
		__m128d v2 = _mm_loadu_pd(vin);
		__m128d ma = _mm_add_pd(v2, intercept);
		_mm_storeu_pd(vin, ma);
		vin += kSSE64;
	}
	int tail = (n % kSSE64);
	while (tail > 0) {
		v[n - tail] = v[n - tail] + intercept1;
		tail--;
	}
} // nifti_add()

staticx void nifti_fma(flt *v, int64_t n, flt slope1, flt intercept1) {
	// multiply+add, out = in * slope + intercept
	if ((slope1 == 1.0f) && (intercept1 == 0.0f))
		return;
	flt *vin = v;
	__m128d intercept = _mm_set1_pd(intercept1);
	__m128d slope = _mm_set1_pd(slope1);
	// #pragma omp parallel for
	for (int64_t i = 0; i + kSSE64 <= n; i += kSSE64) {
		__m128d v2 = _mm_loadu_pd(vin);
		__m128d m = _mm_mul_pd(v2, slope);
		__m128d ma = _mm_add_pd(m, intercept);
		_mm_storeu_pd(vin, ma);
		vin += kSSE64;
	}
	int tail = (n % kSSE64);
	while (tail > 0) {
		v[n - tail] = (v[n - tail] * slope1) + intercept1;
		tail--;
	}
} // nifti_fma()

#endif // end SIMD64

#else  // if SIMD vectorized, else scalar

staticx void nifti_sqrt(flt *v, size_t n) {
	// #pragma omp parallel for
	for (size_t i = 0; i < n; i++)
		v[i] = sqrt(v[i]);
} // nifti_sqrt()

staticx void nifti_mul(flt *v, size_t n, flt slope1) {
	// #pragma omp parallel for
	for (size_t i = 0; i < n; i++)
		v[i] *= slope1;
} // nifti_mul()

staticx void nifti_add(flt *v, size_t n, flt intercept1) {
	// #pragma omp parallel for
	for (size_t i = 0; i < n; i++)
		v[i] += intercept1;
} // nifti_add()

staticx void nifti_fma(flt *v, size_t n, flt slope1, flt intercept1) {
	// #pragma omp parallel for
	for (size_t i = 0; i < n; i++)
		v[i] = (v[i] * slope1) + intercept1;
} // nifti_fma
#endif // if vector SIMD else scalar

#define MY_LITTLE_ENDIAN (((union { unsigned x; unsigned char c; }){1}).c)
#ifdef DT32
staticx bool isnanx(flt f) {
#ifdef __EMSCRIPTEN__
	// return false;
	return isnan(f);
#else
	return isnan(f);
#endif
}
// n.b. isnan disabled by gcc -Ofast and -ffinite-math-only
//  alternative methods have issues with sanitize and wasm
#else

staticx bool isnanx(double d) {
	uint64_t u;
	memcpy(&u, &d, sizeof u); // bit inspection without strict-aliasing UB
#ifdef MY_LITTLE_ENDIAN
	return (u & 0x7FF0000000000000ULL) == 0x7FF0000000000000ULL && (u & 0xFFFFFFFFFFFFFULL);
#else
	return isnan(d); // TODO: detect double NaN on big endian
#endif
}
#endif

staticx inline void transposeXY(flt *img3Din, flt *img3Dout, int *nxp, int *nyp, int nz) {
	// transpose X and Y dimensions: rows <-> columns
	// Note: in future we could use SIMD to transpose values in tiles
	//  https://stackoverflow.com/questions/16737298/what-is-the-fastest-way-to-transpose-a-matrix-in-c
	int nx = *nxp;
	int ny = *nyp;
	size_t vi = 0; // volume offset
	size_t nxy = (size_t)nx * (size_t)ny;
	for (int z = 0; z < nz; z++) {
		size_t zo = (size_t)z * nxy;
		for (int y = 0; y < ny; y++) {
			size_t xo = 0;
			for (int x = 0; x < nx; x++) {
				img3Dout[zo + xo + y] = img3Din[vi];
				xo += (size_t)ny;
				vi += 1;
			}
		}
	}
	*nxp = ny;
	*nyp = nx;
}

staticx inline void transposeXZ(flt *img3Din, flt *img3Dout, int *nxp, int ny, int *nzp) {
	// transpose X and Z dimensions: slices <-> columns
	int nx = *nxp;
	int nz = *nzp;
	size_t nyz = (size_t)ny * (size_t)nz;
	size_t vi = 0; // volume offset
	for (int z = 0; z < nz; z++) {
		for (int y = 0; y < ny; y++) {
			size_t yo = (size_t)y * (size_t)nz;
			size_t zo = 0;
			for (int x = 0; x < nx; x++) {
				img3Dout[z + yo + zo] = img3Din[vi];
				zo += nyz;
				vi += 1;
			}
		}
	}
	*nxp = nz;
	*nzp = nx;
}

staticx flt vx(flt *f, int p, int q) {
	if (p == q) return INFINITY;
	flt ret = ((f[q] + q * q) - (f[p] + p * p)) / (2.0 * q - 2.0 * p);
	if (isnanx(ret))
		ret = INFINITY;
	return ret;
}

staticx int edt(flt *f, int n, flt delta) {
	size_t count = (size_t)n + 2;
	flt *d = (flt *)malloc(count * sizeof(flt));
	flt *z = (flt *)malloc(count * sizeof(flt));
	int *v = (int *)malloc(count * sizeof(int));
	if (!d || !z || !v) {
		free(d);
		free(z);
		free(v);
		return 1;
	}
	if ((delta != 1) && (delta != 0.0)) {
		flt delta2 = 1.0 / (delta * delta);
		for (int q = 0; q < n; q++)
			f[q] *= delta2;
	}
	/*# Find the lower envelope of a sequence of parabolas.
	#   f...source data (returns the Y of the parabola vertex at X)
	#   d...destination data (final distance values are written here)
	#   z...temporary used to store X coords of parabola intersections
	#   v...temporary used to store X coords of parabola vertices
	#   i...resulting X coords of parabola vertices
	#   n...number of pixels in "f" to process
	# Always add the first pixel to the enveloping set since it is
	# obviously lower than all parabolas processed so far.*/
	int k = 0;
	v[0] = 0;
	z[0] = -INFINITY;
	z[1] = INFINITY;
	for (int q = 1; q < n; q++) {
		/* If the new parabola is lower than the right-most parabola in
		# the envelope, remove it from the envelope. To make this
		# determination, find the X coordinate of the intersection (s)
		# between the parabolas with vertices at (q,f[q]) and (p,f[p]).*/
		int p = v[k];
		flt s = vx(f, p, q);
		// while (s <= z[k]) {
		while ((s <= z[k]) && (k > 0)) {
			k = k - 1;
			p = v[k];
			s = vx(f, p, q);
		}
		// # Add the new parabola to the envelope.
		k = k + 1;
		v[k] = q;
		z[k] = s;
		z[k + 1] = INFINITY;
	}
	/*# Go back through the parabolas in the envelope and evaluate them
	# in order to populate the distance values at each X coordinate.*/
	k = 0;
	for (int q = 0; q < n; q++) {
		while (z[k + 1] < q)
			k = k + 1;
		flt dx = (q - v[k]);
		d[q] = dx * dx + f[v[k]];
	}
	if ((delta != 1) && (delta != 0.0)) {
		flt delta2 = delta * delta;
		for (int q = 0; q < n; q++)
			d[q] *= delta2;
	}
	for (int q = 0; q < n; q++)
		f[q] = d[q];
	free(d);
	free(z);
	free(v);
	return 0;
} // edt()

staticx void edt1(flt *df, int n, flt delta) { // first dimension is simple
	flt prevY, v;
	int prevX = 0;
	prevY = INFINITY;
	// forward
	for (int q = 0; q < n; q++) {
		if (df[q] == 0) {
			prevX = q;
			prevY = 0;
		} else
			df[q] = sqr(q - prevX) + prevY;
	}
	// reverse
	prevX = n;
	prevY = INFINITY;
	for (int q = (n - 1); q >= 0; q--) {
		v = sqr(q - prevX) + prevY;
		if (df[q] < v) {
			prevX = q;
			prevY = df[q];
		} else
			df[q] = v;
	}
	if (delta != 1) {
		flt delta2 = delta * delta;
		for (int q = 0; q < n; q++)
			df[q] *= delta2;
	}
} // edt1()

staticx int nifti_edt(nifti_image *nim) {
	// https://github.com/neurolabusc/DistanceFields
	if ((nim->nvox < 1) || (nim->nx < 2) || (nim->ny < 2) || (nim->nz < 1))
		return EXIT_FAILURE;
	if (nim->datatype != DT_CALC)
		return EXIT_FAILURE;
	flt *img = (flt *)nim->data;
	int nvox3D = nim->nx * nim->ny * MAX(nim->nz, 1);
	int nVol = nim->nvox / nvox3D;
	if ((nVol < 1) || ((nvox3D * nVol) != nim->nvox))
		return EXIT_FAILURE;
	int nx = nim->nx;
	int ny = nim->ny;
	int nz = nim->nz;
	flt dx = fabs(nim->dx);
	flt dy = fabs(nim->dy);
	flt dz = fabs(nim->dz);
	if (dx == 0.0)
		dx = 1.0;
	if (dy == 0.0)
		dy = 1.0;
	if (dz == 0.0)
		dz = 1.0;
	flt threshold = 0.0;
	for (size_t i = 0; i < nim->nvox; i++) {
		if (img[i] > threshold)
			img[i] = INFINITY;
		else
			img[i] = 0;
	}
	size_t nRow = MAX(nim->ny, 1);
	nRow *= MAX(nim->nz, 1);
	nRow *= MAX(nVol, 1);
	// EDT in left-right direction
	flt *imgRow = (flt *)nim->data;
	for (int r = 0; r < nRow; r++) {
		edt1(imgRow, nx, dx);
		imgRow += nx;
	}
	// EDT in anterior-posterior direction
	nRow = nim->nx * nim->nz;									  // transpose XYZ to YXZ and blur Y columns with XZ Rows
	for (int v = 0; v < nVol; v++) {							  // transpose each volume separately
		flt *img3D = (flt *)malloc(nvox3D * sizeof(flt)); // alloc for each volume to allow openmp
		if (!img3D)
			return EXIT_FAILURE;
		size_t vo = (size_t)v * (size_t)nvox3D;				  // volume offset
		transposeXY(&img[vo], img3D, &nx, &ny, nz);
		// perform EDT for all "rows"
		flt *imgRow = img3D;
		for (int r = 0; r < nRow; r++) {
			if (edt(imgRow, nx, dy)) {
				free(img3D);
				return EXIT_FAILURE;
			}
			imgRow += nx;
		}
		transposeXY(img3D, &img[vo], &nx, &ny, nz);
		free(img3D);
	} // for each volume
	// EDT in head-foot direction
	nRow = nim->nx * nim->ny; // transpose XYZ to ZXY and blur Z columns with XY Rows
	int failed = 0;
#pragma omp parallel for reduction(|:failed)
	for (int v = 0; v < nVol; v++) {							  // transpose each volume separately
		flt *img3D = (flt *)malloc(nvox3D * sizeof(flt)); // alloc for each volume to allow openmp
		if (!img3D) {
			failed = 1;
			continue;
		}
		size_t vo = (size_t)v * (size_t)nvox3D;				  // volume offset
		int tx = nx;
		int tz = nz;
		transposeXZ(&img[vo], img3D, &tx, ny, &tz);
		// perform EDT for all "rows"
		flt *imgRow = img3D;
		int volume_failed = 0;
		for (int r = 0; r < nRow; r++) {
			if (edt(imgRow, tx, dz)) {
				volume_failed = 1;
				break;
			}
			imgRow += tx;
		}
		if (!volume_failed)
			transposeXZ(img3D, &img[vo], &tx, ny, &tz);
		free(img3D);
		failed |= volume_failed;
	} // for each volume
	if (failed)
		return EXIT_FAILURE;
	nifti_sqrt(img, nim->nvox);
	return EXIT_SUCCESS;
} // nifti_edt()

staticx int nifti_sedt(nifti_image *nim) {
	// signed distance fields, both negative and positive values
	// https://github.com/neurolabusc/DistanceFields
	if ((nim->nvox < 1) || (nim->nx < 2) || (nim->ny < 2) || (nim->nz < 1))
		return EXIT_FAILURE;
	if (nim->datatype != DT_CALC)
		return EXIT_FAILURE;
	int nvox3D = nim->nx * nim->ny * MAX(nim->nz, 1);
	int nVol = nim->nvox / nvox3D;
	if ((nVol < 1) || ((nvox3D * nVol) != nim->nvox))
		return EXIT_FAILURE;
	// clone data
	int ok = nifti_edt(nim);
	if (ok != EXIT_SUCCESS)
		return ok;
	flt *img = (flt *)nim->data;
	if ((uint64_t)nim->nvox > SIZE_MAX / sizeof(flt))
		return EXIT_FAILURE;
	/* Preserve every volume. The old nvox3D allocation was indexed through nim->nvox
	   below, causing an out-of-bounds read for any 4D -sedt input. */
	flt *imgEDT = (flt *)malloc((size_t)nim->nvox * sizeof(flt));
	if (!imgEDT)
		return EXIT_FAILURE;
	memcpy(imgEDT, img, (size_t)nim->nvox * sizeof(flt));
	for (size_t i = 0; i < nim->nvox; i++) {
		if (img[i] > 0.0)
			img[i] = 0;
		else
			img[i] = 1;
	}
	ok = nifti_edt(nim);
	if (ok != EXIT_SUCCESS) {
		free(imgEDT);
		return ok;
	}
	for (size_t i = 0; i < nim->nvox; i++) {
		if (img[i] <= 0.0)
			img[i] = imgEDT[i];
		else
			img[i] = -img[i];
	}
	free(imgEDT);
	return EXIT_SUCCESS;
} // nifti_sedt()

static int nifti_edginess(nifti_image *nim) {
	// Compute scalar field of local vector contrast (Euclidean distance between each voxel and its neighbors)
	if ((nim->nvox < 1) || (nim->nx < 2) || (nim->ny < 2) || (nim->nz < 1))
		return EXIT_FAILURE;
	if (nim->datatype != DT_CALC)
		return EXIT_FAILURE;

	int nx = nim->nx;
	int ny = nim->ny;
	int nz = nim->nz;
	int nvox3D = nx * ny * nz;
	int nVol = nim->nvox / nvox3D;
	if ((nVol < 1) || ((nvox3D * nVol) != nim->nvox))
		return EXIT_FAILURE;

	flt *img = (flt *)nim->data;
	// n.b. calloc guarantees zeroed values
	flt *imgOut = (flt *)calloc(nvox3D, sizeof(flt));
	if (!imgOut)
		return EXIT_FAILURE;
	// offsets to neighbors in 3D volume
	int dx[6] = { -1, 1, 0, 0, 0, 0 };
	int dy[6] = { 0, 0, -1, 1, 0, 0 };
	int dz[6] = { 0, 0, 0, 0, -1, 1 };
	for (int z = 1; z < nz - 1; z++) {
		for (int y = 1; y < ny - 1; y++) {
			for (int x = 1; x < nx - 1; x++) {
				int i = x + y * nx + z * nx * ny;
				flt totalDist = 0.0;
				int nUsed = 0;

				for (int n = 0; n < 6; n++) {
					int xn = x + dx[n];
					int yn = y + dy[n];
					int zn = z + dz[n];
					int j = xn + yn * nx + zn * nx * ny;

					flt dist = 0.0;
					for (int v = 0; v < nVol; v++) {
						flt a = img[i + v * nvox3D];
						flt b = img[j + v * nvox3D];
						flt d = a - b;
						dist += d * d;
					}
					totalDist += sqrtf(dist);
					nUsed++;
				}
				imgOut[i] = totalDist / nUsed; 
			}
		}
	}
	flt mx = imgOut[0];
	for (size_t i = 0; i < nvox3D; i++)
		mx = MAX(mx, imgOut[i]);
	if (mx > 0.0) {
		for (size_t i = 0; i < nvox3D; i++)
			imgOut[i] = imgOut[i] / mx;
	}
	free(nim->data);
	nim->nt = 1;
	nim->nu = 1;
	nim->nv = 1;
	nim->nw = 1;
	nim->nvox = nvox3D;
	nim->data = imgOut;
	return EXIT_SUCCESS;
}


//  "-dilate 1 2" creates isosurface of 1, zeros all voxels beyond distance 2
staticx int nifti_dilate(nifti_image *nim, flt iso, flt dx) {
	int nvox3D = nim->nx * nim->ny * MAX(nim->nz, 1);
	int nVol = nim->nvox / nvox3D;
	if (nVol != 1)
		return 1;
	if (dx <= 0.0) {
		printfx("erode function requires positive dilation (but erode can be 0).\n");
		return EXIT_FAILURE;
	}
	flt *imgIn = (flt *)malloc(nvox3D * sizeof(flt)); // alloc for each volume to allow openmp
	if (!imgIn)
		return EXIT_FAILURE;
	flt *img = (flt *)nim->data;
	memcpy(imgIn, img, nvox3D * sizeof(flt));
	// step 1: threshold and make invert binary
	//  -thr iso -binv
	for (size_t i = 0; i < nim->nvox; i++) {
		if (img[i] >= iso)
			img[i] = 0;
		else
			img[i] = 1;
	}
	if (nifti_edt(nim) != EXIT_SUCCESS) {
		free(imgIn);
		return EXIT_FAILURE;
	}
	for (size_t i = 0; i < nim->nvox; i++) {
		if (img[i] <= dx)
			// within dx of the iso-surface: dilated foreground. Newly grown voxels were
			// background (imgIn = 0), so restoring imgIn here would leave them 0 (no growth);
			// set them to at least `iso` so they survive a re-threshold at `iso` (matches
			// -close's fmax(iso,..) fill), preserving any brighter original. iso must be the
			// dilated value, not 1: a `-dilate 10 dx` grown voxel set to 1 stays below thr 10.
			img[i] = fmax(iso, imgIn[i]);
		else
			img[i] = imgIn[i]; // beyond dx: unchanged (dilation only adds, never removes)
	}
	free(imgIn);
	return 0;
}

// scale voxel intensities 0..1
staticx int nifti_scale01(nifti_image *nim) {
	flt *img = (flt *)nim->data;
	flt mx = img[0];
	flt mn = img[0];
	for (size_t i = 0; i < nim->nvox; i++) {
		mx = MAX(mx, img[i]);
		mn = MIN(mn, img[i]);
	}
	// printfx("range %g..%g\n", mn, mx);
	if (mn >= mx) return EXIT_FAILURE;
	flt rescale = 1.0 / (mx - mn);
	for (size_t i = 0; i < nim->nvox; i++)
		img[i] = (img[i] - mn) * rescale;
	return EXIT_SUCCESS;
}

//  "-close 1 2" creates isosurface of 1, zeros all voxels distance 2 of this
staticx int nifti_erode(nifti_image *nim, flt iso, flt dx) {
	int nvox3D = nim->nx * nim->ny * MAX(nim->nz, 1);
	int nVol = nim->nvox / nvox3D;
	if (nVol != 1)
		return 1;
	if (dx <= 0.0) {
		printfx("erode function requires positive dilation (but erode can be 0).\n");
		return EXIT_FAILURE;
	}
	flt *imgIn = (flt *)malloc(nvox3D * sizeof(flt)); // alloc for each volume to allow openmp
	if (!imgIn)
		return EXIT_FAILURE;
	flt *img = (flt *)nim->data;
	memcpy(imgIn, img, nvox3D * sizeof(flt));
	// step 1: threshold and make invert binary
	//  -thr iso -binv
	for (size_t i = 0; i < nim->nvox; i++) {
		if (img[i] >= iso)
			img[i] = 1;
		else
			img[i] = 0;
	}
	if (nifti_edt(nim) != EXIT_SUCCESS) {
		free(imgIn);
		return EXIT_FAILURE;
	}
	for (size_t i = 0; i < nim->nvox; i++) {
		if (img[i] >= dx)
			img[i] = imgIn[i];
		else
			img[i] = 0.0;
	}
	free(imgIn);
	return 0;
}

// "-close 1 2 3" with arguments iso, dx1, dx2 is an alias for
// niimath scalar -thr $iso -binv -edt -thr $dx1 -binv -edt -thr $dx2 -bin -mul $iso -max scalar imgout
staticx int nifti_close(nifti_image *nim, flt iso, flt dx1, flt dx2) {
	int nvox3D = nim->nx * nim->ny * MAX(nim->nz, 1);
	int nVol = nim->nvox / nvox3D;
	if (nVol != 1)
		return 1;
	if (dx1 <= 0.0) {
		printfx("close function requires positive dilation (but erode can be 0).\n");
		return EXIT_FAILURE;
	}
	flt *imgIn = (flt *)malloc(nvox3D * sizeof(flt)); // alloc for each volume to allow openmp
	if (!imgIn)
		return EXIT_FAILURE;
	flt *img = (flt *)nim->data;
	memcpy(imgIn, img, nvox3D * sizeof(flt));
	// step 1: threshold and make invert binary
	//  -thr iso -binv
	for (size_t i = 0; i < nim->nvox; i++) {
		if (img[i] >= iso)
			img[i] = 0;
		else
			img[i] = 1;
	}
	// step2 apply distance transform to DILATE (required)
	//  -edt
	if (nifti_edt(nim) != EXIT_SUCCESS) {
		free(imgIn);
		return EXIT_FAILURE;
	}
	// step 3: threshold and make invert binary
	//  -thr $dx1 -binv
	for (size_t i = 0; i < nim->nvox; i++) {
		if (img[i] >= dx1)
			img[i] = 0;
		else
			img[i] = 1;
	}
	// step4 apply distance transform to ERODE (optional)
	//  -edt
	if (dx2 > 0.0) {
		if (nifti_edt(nim) != EXIT_SUCCESS) {
			free(imgIn);
			return EXIT_FAILURE;
		}
		// step 5: threshold and make binary, set surviving voxels to iso
		//  -thr $dx2 -bin -mul $iso
		for (size_t i = 0; i < nim->nvox; i++) {
			if (img[i] < dx2)
				img[i] = 0;
			// else
			//	img[i] = iso;
		}
	}
	// step 6 - voxel is brightest of original and mask
	//  -max scalar
	for (size_t i = 0; i < nim->nvox; i++) {
		if (img[i] > 0)
			img[i] = fmax(iso, imgIn[i]);
		else
			img[i] = imgIn[i];
	}
	free(imgIn);
	return 0;
}

staticx int nifti_hollow(nifti_image *nim, flt threshold, flt wallThickness) {
	flt thick = fabs(wallThickness);
	int nvox3D = nim->nx * nim->ny * MAX(nim->nz, 1);
	int nVol = nim->nvox / nvox3D;
	if (nVol != 1)
		return 1;
	flt *img3D = (flt *)malloc(nvox3D * sizeof(flt)); // alloc for each volume to allow openmp
	if (!img3D)
		return EXIT_FAILURE;
	flt *img = (flt *)nim->data;
	int nThresh = 0;
	flt mn = img[0];
	for (size_t i = 0; i < nim->nvox; i++) {
		img3D[i] = img[i];
		mn = fmin(mn, img3D[i]);
		if (img[i] >= threshold) {
			img[i] = 1;
			nThresh++;
		} else
			img[i] = 0;
	}
	if (nThresh < 1) {
		printfx("Hollow error, no voxels survive threshold %g\n", threshold);
		free(img3D);
		return 1;
	}
#ifdef NII2MESH
#ifdef DT32
	int conn = 6;
	size_t dim[3] = {(size_t)nim->nx, (size_t)nim->ny, (size_t)nim->nz};
	// select largest item, fill bubbles
	bwlabel(img, conn, dim, true, true);
#endif
#endif
	int ret = nifti_edt(nim);
	if (ret != EXIT_SUCCESS) {
		free(img3D);
		return ret;
	}
	// measure thickest depth
	float mx = img[0];
	int mxidx = 0;
	for (size_t i = 0; i < nim->nvox; i++) {
		if (img[i] > mx) {
			mx = img[i];
			mxidx = i;
		}
	}
	if (mx <= thick) {
		printfx("Hollow error, no surface deeper than %g (deepest point %g)\n", thick, mx);
		free(img3D);
		return 1;
	}
	for (size_t i = 0; i < nim->nvox; i++) {
		if (img[i] > thick)
			img[i] = mn;
		else
			img[i] = img3D[i];
	}
	free(img3D);
	if (wallThickness < 0.0) {
		// hollow 3D printing often requires escape hole
		//  we will create a hole to one of the deepest voxels
		int nx = nim->nx;
		int ny = nim->ny;
		int nz = nim->nz;
		int nxy = nx * ny;
		int z = floor(mxidx / nxy);
		mxidx %= nxy;
		int y = floor(mxidx / nx);
		int x = mxidx % nx;
		// size of escape hole
		int escape = ceil(thick / 1.0);
		// for (size_t zi = 0; zi < z; zi++) {
		for (int zi = z - escape; zi < (z + escape); zi++) {
			// for (size_t yi = y-thick2; yi <= (y+thick2); yi++) {
			for (int yi = y; yi < ny; yi++) {
				for (int xi = x - escape; xi <= (x + escape); xi++) {
					int xclamp = MIN(MAX(xi, 0), nx - 1);
					int zclamp = MIN(MAX(zi, 0), nz - 1);
					int idx = xclamp + (yi * nx) + (zclamp * nxy);
					img[idx] = mn;
				}
			}
		}
	}
	//		nifti_hollow(nim, thresh, thick);
	return ret;
}

// kernelWid influences width of kernel, use negative values for round, positive for ceil
//  kenrnelWid of 2.5 means the kernel will be (2 * ceil(2.5 * sigma))+1 voxels wide
//  kenrnelWid of -6.0 means the kernel will be (2 * round(6.0 * sigma))+1 voxels wide
//  2.5 AFNI ceil(2.5) https://github.com/afni/afni/blob/25e77d564f2c67ff480fa99a7b8e48ec2d9a89fc/src/edt_blur.c#L1391
//  -6 SPM round(6) https://github.com/spm/spm12/blob/3085dac00ac804adb190a7e82c6ef11866c8af02/spm_smooth.m#L97
//  -6 FSL round(6) (estimated)
//  -3 opencv round(3) or round(4) depending on datatype https://github.com/opencv/opencv/blob/9c23f2f1a682faa9f0b2c2223a857c7d93ba65a6/modules/imgproc/src/smooth.cpp#L3782
// bioimagesuite floor(1.5) https://github.com/bioimagesuiteweb/bisweb/blob/210d678c92fd404287fe5766136379ec94750eb2/js/utilities/bis_imagesmoothreslice.js#L133

// Gaussian blur, https://github.com/neurolabusc/niiSmooth
/* Blur the leading dimension of contiguous rows. Allocate all scratch before
   modifying the image so allocation failure leaves the input unchanged. */
// Blur one contiguous row via a full symmetric contiguous kernel (kc[i], NOT k[abs(i)]). Keep the
// variable-bound borders scalar, and process eight adjacent interior outputs per tap loop. The eight
// independent accumulators let the SLP vectorizer use SIMD lanes across output voxels, avoiding the
// horizontal lane reduction that wasm otherwise emits for every voxel. Same taps and accumulation
// order per output as the scalar path.
staticx void blur_row(const flt *tmp, flt *row, int nx, int cutoffvox, const flt *kc,
					   const int *kStart, const int *kEnd, const flt *kWeight) {
	int xlo = MIN(cutoffvox, nx);
	int xhi = MAX(nx - cutoffvox, xlo);
	int x = 0;
	for (; x < xlo; x++) {
		flt sum = 0;
		for (int i = kStart[x]; i <= kEnd[x]; i++) sum += tmp[x + i] * kc[i];
		row[x] = sum * kWeight[x];
	}
	for (; (xhi - x) >= 8; x += 8) {
		flt sum0 = 0;
		flt sum1 = 0;
		flt sum2 = 0;
		flt sum3 = 0;
		flt sum4 = 0;
		flt sum5 = 0;
		flt sum6 = 0;
		flt sum7 = 0;
		for (int i = -cutoffvox; i <= cutoffvox; i++) {
			flt w = kc[i];
			sum0 += tmp[x + i] * w;
			sum1 += tmp[x + i + 1] * w;
			sum2 += tmp[x + i + 2] * w;
			sum3 += tmp[x + i + 3] * w;
			sum4 += tmp[x + i + 4] * w;
			sum5 += tmp[x + i + 5] * w;
			sum6 += tmp[x + i + 6] * w;
			sum7 += tmp[x + i + 7] * w;
		}
		row[x] = sum0 * kWeight[x];
		row[x + 1] = sum1 * kWeight[x + 1];
		row[x + 2] = sum2 * kWeight[x + 2];
		row[x + 3] = sum3 * kWeight[x + 3];
		row[x + 4] = sum4 * kWeight[x + 4];
		row[x + 5] = sum5 * kWeight[x + 5];
		row[x + 6] = sum6 * kWeight[x + 6];
		row[x + 7] = sum7 * kWeight[x + 7];
	}
	for (; x < xhi; x++) {
		flt sum = 0;
		for (int i = -cutoffvox; i <= cutoffvox; i++) sum += tmp[x + i] * kc[i];
		row[x] = sum * kWeight[x];
	}
	for (; x < nx; x++) {
		flt sum = 0;
		for (int i = kStart[x]; i <= kEnd[x]; i++) sum += tmp[x + i] * kc[i];
		row[x] = sum * kWeight[x];
	}
}

staticx int smooth_gauss_blur1d(flt *img, int nx, nvox_t nRow, flt xmm,
								 flt sigma_mm, flt kernelWid, int parallel) {
	if ((xmm == 0) || (nx < 2) || (nRow < 1) || (sigma_mm <= 0.0))
		return 0;
	flt sigma = sigma_mm / xmm;
	double radius = fabs((double)kernelWid * (double)sigma);
	int cutoffvox = (!(radius < nx - 1)) ? nx - 1
					: (kernelWid < 0) ? (int)lround(radius) : (int)ceil(radius);
	cutoffvox = MAX(cutoffvox, 1);

	size_t kBytes, indexBytes, rowBytes, kfullBytes;
	size_t kCount = (size_t)cutoffvox + 1;
	size_t kfullCount = ((size_t)2 * (size_t)cutoffvox) + 1;
	if (nii_mul_size(kCount, sizeof(flt), &kBytes) ||
		nii_mul_size((size_t)nx, sizeof(int), &indexBytes) ||
		nii_mul_size((size_t)nx, sizeof(flt), &rowBytes) ||
		nii_mul_size(kfullCount, sizeof(flt), &kfullBytes))
		return 1;
	flt *k = (flt *)malloc(kBytes);
	int *kStart = (int *)malloc(indexBytes);
	int *kEnd = (int *)malloc(indexBytes);
	flt *kWeight = (flt *)malloc(rowBytes);
	if (!k || !kStart || !kEnd || !kWeight) {
		free(k);
		free(kStart);
		free(kEnd);
		free(kWeight);
		return 1;
	}
	flt expd = 2 * sigma * sigma;
	for (size_t i = 0; i < kCount; i++)
		k[i] = FLT_EXP(-1.0f * ((flt)i * (flt)i) / expd);
	// Contiguous symmetric kernel so blur_row reads weights contiguously (kc[i]).
	flt *kfull = (flt *)malloc(kfullBytes);
	if (!kfull) { free(k); free(kStart); free(kEnd); free(kWeight); return 1; }
	for (size_t i = 0; i < kfullCount; i++) {
		size_t distance = (i < (size_t)cutoffvox) ? (size_t)cutoffvox - i : i - (size_t)cutoffvox;
		kfull[i] = k[distance];
	}
	const flt *kc = kfull + cutoffvox;
	for (int i = 0; i < nx; i++) {
		kStart[i] = MAX(-cutoffvox, -i);
		kEnd[i] = MIN(cutoffvox, nx - i - 1);
		if ((i > 0) && (kStart[i] == kStart[i - 1]) && (kEnd[i] == kEnd[i - 1])) {
			kWeight[i] = kWeight[i - 1];
			continue;
		}
		flt wt = 0.0f;
		for (int j = kStart[i]; j <= kEnd[i]; j++)
			wt += k[abs(j)];
		kWeight[i] = 1 / wt;
	}

	int failed = 0;
#if defined(_OPENMP)
	if (parallel) {
		int nthreads = (int)MIN((nvox_t)omp_get_max_threads(), nRow);
		flt **scratch = (flt **)calloc((size_t)nthreads, sizeof(flt *));
		if (!scratch)
			failed = 1;
		else {
			for (int t = 0; t < nthreads; t++) {
				scratch[t] = (flt *)malloc(rowBytes);
				if (!scratch[t]) {
					failed = 1;
					break;
				}
			}
			if (!failed) {
#pragma omp parallel for num_threads(nthreads)
				for (nvox_t y = 0; y < nRow; y++) {
					flt *tmp = scratch[omp_get_thread_num()];
					flt *row = img + ((size_t)nx * (size_t)y);
					xmemcpy(tmp, row, rowBytes);
					blur_row(tmp, row, nx, cutoffvox, kc, kStart, kEnd, kWeight);
				}
			}
			for (int t = 0; t < nthreads; t++)
				free(scratch[t]);
			free(scratch);
		}
	} else
#else
	(void)parallel;
#endif
	{
		flt *tmp = (flt *)malloc(rowBytes);
		if (!tmp)
			failed = 1;
		else {
			flt *row = img;
			for (nvox_t y = 0; y < nRow; y++) {
				xmemcpy(tmp, row, rowBytes);
				blur_row(tmp, row, nx, cutoffvox, kc, kStart, kEnd, kWeight);
				row += nx;
			}
			free(tmp);
		}
	}

	free(k);
	free(kfull);
	free(kStart);
	free(kEnd);
	free(kWeight);
	return failed;
}

staticx int smooth_gauss_volume(flt *data, int nx, int ny, int nz,
								 flt dx, flt dy, flt dz,
								 flt sigma_x_mm, flt sigma_y_mm, flt sigma_z_mm,
								 flt kernel_width, size_t nvox3D, int parallel) {
	if ((sigma_x_mm > 0.0) && (nx >= 2) &&
		smooth_gauss_blur1d(data, nx, (nvox_t)ny * nz, dx, sigma_x_mm, kernel_width, parallel))
		return 1;

	if ((sigma_y_mm > 0.0) && (ny >= 2)) {
		flt *transposed = (flt *)malloc(nvox3D * sizeof(flt));
		if (!transposed)
			return 1;
		int tx = nx;
		int ty = ny;
		transposeXY(data, transposed, &tx, &ty, nz);
		int rc = smooth_gauss_blur1d(transposed, ny, (nvox_t)nx * nz, dy,
									 sigma_y_mm, kernel_width, parallel);
		int bx = ny;
		int by = nx;
		transposeXY(transposed, data, &bx, &by, nz);
		free(transposed);
		if (rc)
			return 1;
	}

	if ((sigma_z_mm > 0.0) && (nz >= 2)) {
		flt *transposed = (flt *)malloc(nvox3D * sizeof(flt));
		if (!transposed)
			return 1;
		int tx = nx;
		int tz = nz;
		transposeXZ(data, transposed, &tx, ny, &tz);
		int rc = smooth_gauss_blur1d(transposed, nz, (nvox_t)nx * ny, dz,
									 sigma_z_mm, kernel_width, parallel);
		int bx = nz;
		int bz = nx;
		transposeXZ(transposed, data, &bx, ny, &bz);
		free(transposed);
		if (rc)
			return 1;
	}
	return 0;
}

/* Typed raw-buffer backend. Sigma values are millimetres; a negative kernel width
   selects a rounded rather than ceiled radius. Volumes are independent and stored
   contiguously in NIfTI order. */
int NIFTI_SMOOTH_GAUSS_TYPED(flt *data, int nx, int ny, int nz, int nvol,
								 flt dx, flt dy, flt dz,
								 flt sigma_x_mm, flt sigma_y_mm, flt sigma_z_mm,
								 flt kernel_width) {
	if (!data || (nx < 1) || (ny < 1) || (nz < 1) || (nvol < 1))
		return 1;
	size_t nxy;
	size_t nvox3D;
	size_t nvox;
	if (nii_mul_size((size_t)nx, (size_t)ny, &nxy) ||
		nii_mul_size(nxy, (size_t)nz, &nvox3D) ||
		nii_mul_size(nvox3D, (size_t)nvol, &nvox) ||
		(nvox3D < 2) ||
		(nvox > (SIZE_MAX / sizeof(flt))))
		return 1;
	/* nvox3D may exceed INT_MAX for a huge single volume: rows are length nx (fits int),
	   the row count is nvox_t inside smooth_gauss_blur1d. Under FORCE_INT32_MAX the caller's
	   choke point has already rejected any > INT_MAX image, so this stays 32-bit-safe there. */
	if ((sigma_x_mm <= 0.0) && (sigma_y_mm <= 0.0) && (sigma_z_mm <= 0.0))
		return 0;
#if defined(_OPENMP)
	int parallel = omp_get_max_threads() > 1;
	if (parallel && (nvol > 1)) {
		int failed = 0;
#pragma omp parallel for reduction(|:failed)
		for (int v = 0; v < nvol; v++)
			failed |= smooth_gauss_volume(data + ((size_t)v * nvox3D), nx, ny, nz,
											 dx, dy, dz, sigma_x_mm, sigma_y_mm, sigma_z_mm,
											 kernel_width, nvox3D, 0);
		return failed;
	}
#else
	int parallel = 0;
#endif
	for (int v = 0; v < nvol; v++) {
		if (smooth_gauss_volume(data + ((size_t)v * nvox3D), nx, ny, nz,
								 dx, dy, dz, sigma_x_mm, sigma_y_mm, sigma_z_mm,
								 kernel_width, nvox3D, parallel))
			return 1;
	}
	return 0;
}

static int nifti_smooth_gauss(nifti_image *nim, flt sigma_x_mm, flt sigma_y_mm,
								 flt sigma_z_mm, flt kernel_width) {
	if (!nim || (nim->nx < 1) || (nim->ny < 1) || (nim->nz < 1)) {
		printfx("Image size too small for Gaussian blur.\n");
		return 1;
	}
	if (nim->datatype != DT_CALC)
		return 1;
	size_t nxy;
	size_t nvox3D;
	if (nii_mul_size((size_t)nim->nx, (size_t)nim->ny, &nxy) ||
		nii_mul_size(nxy, (size_t)nim->nz, &nvox3D) ||
		(nvox3D < 2)) {
		printfx("Image size too small for Gaussian blur.\n");
		return 1;
	}
	if ((nim->nvox < 1) || ((uint64_t)nim->nvox % nvox3D))
		return 1;
	size_t nvol = (size_t)((uint64_t)nim->nvox / nvox3D);
	if (nvol > (size_t)INT_MAX)
		return 1;
	if ((sigma_x_mm == 0) && (sigma_y_mm == 0) && (sigma_z_mm == 0))
		return 0;
	if (sigma_x_mm < 0)
		sigma_x_mm = -sigma_x_mm * nim->dx;
	if (sigma_y_mm < 0)
		sigma_y_mm = -sigma_y_mm * nim->dy;
	if (sigma_z_mm < 0)
		sigma_z_mm = -sigma_z_mm * nim->dz;

	return NIFTI_SMOOTH_GAUSS_TYPED((flt *)nim->data,
									 nim->nx, nim->ny, nim->nz, (int)nvol,
									 nim->dx, nim->dy, nim->dz,
									 sigma_x_mm, sigma_y_mm, sigma_z_mm,
									 kernel_width);
} // nifti_smooth_gauss()

#undef FLT_EXP
#undef NIFTI_SMOOTH_GAUSS_TYPED

staticx int nifti_robust_range(nifti_image *nim, flt *pct2, flt *pct98, int positiveOnly) {
	// https://www.jiscmail.ac.uk/cgi-bin/webadmin?A2=fsl;31f309c1.1307
	//  robust range is essentially the 2nd and 98th percentiles
	//  "but ensuring that the majority of the intensity range is captured, even for binary images."
	//  fsl uses 1000 bins, also limits for volumes less than 100 voxels taylor.hanayik@ndcn.ox.ac.uk 20190107
	// APPROXIMATION: this is a single 1000-bin pass; FSL iteratively refines. Thresholds (-thrp/-thrP/
	//  -uthrp/-uthrP) are FSL-exact for discrete/well-separated intensities, but can differ by a few
	//  voxels whose value falls exactly on a bin cutoff of a continuous distribution. positiveOnly
	//  (capital -P ops) selects the range from POSITIVE voxels, matching FSL; the lowercase ops keep
	//  all nonzero voxels. Exact iterative parity is a separate compatibility decision (predates #67).
	// fslstats trick -r
	//  0.000000 1129.141968
	// niimath >fslstats trick -R
	//  0.000000 2734.000000
	*pct2 = 0.0;
	*pct98 = 1.0;
	if (nim->nvox < 1)
		return 1;
	if (nim->datatype != DT_CALC)
		return 1;
	flt *f32 = (flt *)nim->data;
	flt mn = INFINITY;
	flt mx = -INFINITY;
	size_t nZero = 0;
	size_t nExcluded = 0;
	/* Finiteness via a magnitude guard (survives -ffast-math): NaN fails both comparisons,
	   and +/-Inf falls outside +/-DBL_MAX. Excluding non-finite voxels here AND from the
	   histogram below is essential — otherwise mx=+Inf makes scl and every bin index NaN,
	   and (int)NaN is undefined behavior (crash under UBSan). */
	for (size_t i = 0; i < nim->nvox; i++) {
		if (!(f32[i] >= -DBL_MAX && f32[i] <= DBL_MAX)) {
			nExcluded++;
			continue;
		}
		if (f32[i] == 0.0)
			nZero++;
		if (positiveOnly && f32[i] <= 0.0) {
			nExcluded++;
			continue;
		}
		mn = fmin(f32[i], mn);
		mx = fmax(f32[i], mx);
	}
	if ((nZero > 0) && (mn > 0.0) && (!positiveOnly))
		mn = 0.0;
	if (mn > mx)
		return 0; // all NaN
	if (mn == mx) {
		*pct2 = mn;
		*pct98 = mx;
		return 0;
	}
	size_t nIncluded = nim->nvox - nExcluded;
	size_t n2pct = round(nIncluded * 0.02);
	if ((n2pct < 1) || (mn == mx) || (nIncluded < 100)) { // T Hanayik mentioned issue with very small volumes
		*pct2 = mn;
		*pct98 = mx;
		return 0;
	}
#define nBins 1001
	flt fspan = mx - mn;
	/* FSL's robust-range implementation assumes a representable span. Avoid its undefined
	   float-to-int conversion for pathological finite extrema, but do not invent different
	   percentile semantics: return the observed endpoints and let the caller retain its historical
	   arithmetic. */
	if (!(fspan > 0.0 && fspan <= DBL_MAX)) {
		*pct2 = mn;
		*pct98 = mx;
		return 0;
	}
	flt scl = (nBins - 1) / fspan;
	/* A huge image can put more than INT_MAX voxels in one bin. size_t avoids signed
	   overflow while matching the wide counters used by the percentile walk below. */
	size_t hist[nBins];
	for (int i = 0; i < nBins; i++)
		hist[i] = 0;
	for (size_t i = 0; i < nim->nvox; i++) {
		if (!(f32[i] >= -DBL_MAX && f32[i] <= DBL_MAX))
			continue;
		if (positiveOnly && f32[i] <= 0.0)
			continue;
		int b = (int)round((f32[i] - mn) * scl);
		if (b < 0) b = 0; else if (b >= nBins) b = nBins - 1; // defensive clamp
		hist[b]++;
	}
	size_t n = 0;
	size_t lo = 0;
	while (n < n2pct) {
		n += hist[lo];
		// if (lo < 10)
		//	printf("%zu %zu %zu %d\n",lo, n, n2pct, ignoreZeroVoxels);
		lo++;
	}
	lo--; // remove final increment
	n = 0;
	int hi = nBins;
	while (n < n2pct) {
		hi--;
		n += hist[hi];
	}
	if (lo == hi) { // MAJORITY are not black or white
		int ok = -1;
		while (ok != 0) {
			if (lo > 0) {
				lo--;
				if (hist[lo] > 0)
					ok = 0;
			}
			if ((ok != 0) && (hi < (nBins - 1))) {
				hi++;
				if (hist[hi] > 0)
					ok = 0;
			}
			if ((lo == 0) && (hi == (nBins - 1)))
				ok = 0;
		} // while not ok
	} // if lo == hi
	*pct2 = (lo) / scl + mn;
	*pct98 = (hi) / scl + mn;
	// printf("full range %g..%g (excluded voxels=%zu) robust range %g..%g\n", mn, mx, nExcluded, *pct2, *pct98);
	return 0;
}

staticx flt *padImg3D(flt *imgIn, int *nx, int *ny, int *nz) {
	// create an image with new first and last columns, rows, slices
	if (!imgIn || !nx || !ny || !nz || *nx < 1 || *ny < 1 || *nz < 1 ||
		*nx > INT_MAX - 2 || *ny > INT_MAX - 2 || *nz > INT_MAX - 2)
		return NULL;
	int nxIn = (*nx);
	int nxOut = (*nx) + 2;
	int nyOut = (*ny) + 2;
	int nzOut = (*nz) + 2;
	size_t nxy, nvox3D, bytes;
	if (nii_mul_size((size_t)nxOut, (size_t)nyOut, &nxy) ||
		nii_mul_size(nxy, (size_t)nzOut, &nvox3D) || nvox3D > INT_MAX ||
		nii_mul_size(nvox3D, sizeof(flt), &bytes))
		return NULL;
	flt *imgOut = (flt *)calloc(nvox3D, sizeof(flt));
	if (!imgOut)
		return NULL;
	flt *imgOutP = imgOut;
	flt *imgInP = imgIn;
	imgOutP += 1;
	for (int z = 0; z < nzOut; z++)
		for (int y = 0; y < nyOut; y++) {
			if ((z > 0) && (y > 0) && (z < (nzOut - 1)) && (y < (nyOut - 1))) {
				xmemcpy(imgOutP, imgInP, nxIn * sizeof(flt)); // dest, src, count
				imgInP += nxIn;
			}
			imgOutP += nxOut;
		}
	*nx = nxOut;
	*ny = nyOut;
	*nz = nzOut;
	return imgOut;
}

staticx int nifti_binarize(nifti_image *nim, flt threshold) { // binarize image using Otsu's method
	if (nim->nvox < 1)
		return 1;
	flt *inimg = (flt *)nim->data;
	for (int i = 0; i < nim->nvox; i++) {
		if (isnanx(inimg[i]))
			continue;
		inimg[i] = (inimg[i] < threshold) ? 0.0 : 1.0;
	}
	nim->scl_inter = 0.0;
	nim->scl_slope = 1.0;
	nim->cal_min = 0.0;
	nim->cal_max = 1.0;
	return 0;
}

/*staticx flt brightest_voxel(nifti_image *nim) {
	if (nim->nvox < 1)
		return 0.0;
	flt *img = (flt *)nim->data;
	flt mx = -INFINITY; //in case 1st voxel is NaN
	for (int i = 0; i < nim->nvox; i++) {
		if (isnanx(img[i])) continue;
		mx = MAX(mx, img[i]);
	}
	return mx;
}*/

staticx flt darkest_voxel(nifti_image *nim) {
	if (nim->nvox < 1)
		return 0.0;
	flt *img = (flt *)nim->data;
	flt mn = INFINITY; // in case 1st voxel is NaN
	for (int i = 0; i < nim->nvox; i++) {
		if (isnanx(img[i]))
			continue;
		mn = MIN(mn, img[i]);
	}
	return mn;
}

staticx int nifti_mask_below(nifti_image *nim, flt threshold, int isZeroFill) {
	// if isZeroFill set dark voxels to zero
	// else set dark voxels to darkest
	if (nim->nvox < 1)
		return 1;
	flt *inimg = (flt *)nim->data;
	flt fill = 0.0;
	if (!isZeroFill)
		fill = darkest_voxel(nim);
	for (int i = 0; i < nim->nvox; i++) {
		if ((isnanx(inimg[i])) || (inimg[i] >= threshold))
			continue;
		inimg[i] = fill;
	}
	return 0;
}

staticx int nifti_mask_below_dilate(nifti_image *nim, flt threshold, int isZeroFill) {
	// mask dark voxels to zero ONLY if surrounded by other dark voxels
	//  this 'feathers' the edges of bright objects, capturing partial volumes
	//  isZeroFill determines if masked voxels are set to zero or the global darkest value
	if (nim->nvox < 1)
		return 1;
	if ((nim->nx < 3) || (nim->ny < 3) || (nim->nz < 3))
		return nifti_mask_below(nim, threshold, isZeroFill);
	flt *inimg = (flt *)nim->data;
	uint8_t *vxs = (uint8_t *)malloc(nim->nvox * sizeof(uint8_t));
	if (!vxs)
		return 1;
	memset(vxs, 0, nim->nvox * sizeof(uint8_t));
	for (int i = 0; i < nim->nvox; i++) {
		if ((isnanx(inimg[i])) || (inimg[i] >= threshold))
			vxs[i] = 1;
	}
	size_t nx = nim->nx;
	size_t nxy = nx * nim->ny;
	size_t nvox3D = nxy * MAX(nim->nz, 1);
	size_t nVol = nim->nvox / nvox3D;
	for (int v = 0; v < nVol; v++) {
		uint8_t *vxs2 = (uint8_t *)malloc(nvox3D * sizeof(uint8_t));
		if (!vxs2) {
			free(vxs);
			return 1;
		}
		uint8_t *tmp = vxs + (v * nvox3D);
		xmemcpy(vxs2, tmp, nvox3D * sizeof(uint8_t)); // dest,src,bytes
		size_t iv = (v * nvox3D);
		for (int z = 1; z < (nim->nz - 1); z++) {
			for (int y = 1; y < (nim->ny - 1); y++) {
				size_t iyz = +(z * nxy) + (y * nim->nx);
				for (int x = 1; x < (nx - 1); x++) {
					size_t vx = iyz + x;
					if (vxs[vx + iv] == 1)
						continue;
					if ((vxs2[vx - 1] == 1) || (vxs2[vx + 1] == 1) || (vxs2[vx - nx] == 1) || (vxs2[vx + nx] == 1) || (vxs2[vx - nxy] == 1) || (vxs2[vx + nxy] == 1))
						vxs[vx + iv] = 1;
				} // x
			} // y
		} // z
		free(vxs2);
	} // v
	flt fill = 0.0;
	if (!isZeroFill)
		fill = darkest_voxel(nim);
	for (size_t i = 0; i < nim->nvox; i++) {
		if (vxs[i] == 0)
			inimg[i] = fill;
	}
	free(vxs);
	return 0;
}

staticx int nifti_h2c(nifti_image *nim, bool is_inverse) {
	// lossless conversion of Hounsfield to Cormack Units (and back)
	//   https://pubmed.ncbi.nlm.nih.gov/22440645/
	//  n.b. that this clamps the darks voxels to -1000 HU (air)
	//    some GE CT use exceptionally dark voxels to indicate voxels outside FOV
	//    an example where unsampled voxels have a value of -1500 are here:
	//      https://github.com/neurolabusc/dcm_qa_ct
	//    Be aware that the clamping is not lossless for these extreme values
	//    This is intentional, improving performance of tools that assume air is darkest
	flt k_min = -1000.0;
	flt k_uninteresting_dark_units = 900.0;
	flt k_interesting_mid_units = 200.0;
	flt k_scale_ratio = 10.0;
	flt *img = (flt *)nim->data;
	if (is_inverse) {
		// Calculate scaled interesting mid units for inverse operation
		flt k_interesting_mid_units_scaled = k_interesting_mid_units * k_scale_ratio;
		for (int i = 0; i < nim->nvox; i++) {
			flt base = img[i] + k_min; // translate so min value is 0
			flt boost = img[i] - k_uninteresting_dark_units;
			boost = MAX(boost, 0.0);
			boost = MIN(boost, k_interesting_mid_units_scaled);
			boost = (boost / k_scale_ratio) * (k_scale_ratio - 1);
			img[i] = base - boost;
		}
	} else {
		// Convert image by setting minimum and boosting mid-range values
		for (int i = 0; i < nim->nvox; i++) {
			img[i] = MAX(img[i], k_min);
			img[i] = img[i] - k_min;
			flt boost = img[i] - k_uninteresting_dark_units;
			boost = MAX(boost, 0.0);
			boost = MIN(boost, k_interesting_mid_units);
			boost = boost * (k_scale_ratio - 1);
			img[i] += boost;
		}
	}
	return 0;
} // nifti_h2c()

staticx int otsu_thresholds(nifti_image *nim, int mode, flt *darkThresh, flt *midThresh,
							 flt *brightThresh, flt *threshold) { // thresholds using Otsu's method
	// mode is 1..5 corresponding to 3/4, 2/3, 1/2 1/3 and 1/4 compartments made dark
	// makeBinary: -1 replace dark with darkest, 0 = replace dark with 0, 1 = binary (0 or 1)
	if ((nim->nvox < 1) || (nim->datatype != DT_CALC))
		return 1;
	// Create histogram of intensity frequency
	//  hist[0..kOtsuBins-1]: each bin is number of pixels with this intensity
	flt mn, mx;
	if (nifti_robust_range(nim, &mn, &mx, 0) != 0)
		return 1;
	if (mn >= mx)
		return 1; // no variability
#define kOtsuBins 256
	flt *inimg = (flt *)nim->data;
	flt span = mx - mn;
	if (!(span > 0.0 && span <= DBL_MAX)) {
		printfx("Otsu requires a finite representable intensity range\n");
		return 1;
	}
	flt scl = (kOtsuBins - 1) / span;
	// create histogram
	int *hist = (int *)nii_malloc(kOtsuBins, sizeof(int));
	for (int i = 0; i < kOtsuBins; i++)
		hist[i] = 0;
	for (int i = 0; i < nim->nvox; i++) {
		if (!(inimg[i] >= -DBL_MAX && inimg[i] <= DBL_MAX))
			continue;
		int idx = (int)round((inimg[i] - mn) * scl);
		idx = MIN(idx, kOtsuBins - 1);
		idx = MAX(idx, 0);
		hist[idx]++;
	}
	// estimate Otsu
	int dark, mid, bright;
	int thresh = nii_otsu(hist, kOtsuBins, mode, &dark, &mid, &bright);
	free(hist);
	*darkThresh = (dark / scl) + mn;
	*midThresh = (mid / scl) + mn;
	*brightThresh = (bright / scl) + mn;
	if (threshold)
		*threshold = (thresh / scl) + mn;
	return 0;
}

staticx int nifti_otsu(nifti_image *nim, int mode, int makeBinary) { // binarize image using Otsu's method
	// mode is 1..5 corresponding to 3/4, 2/3, 1/2 1/3 and 1/4 compartments made dark
	// makeBinary: -1 replace dark with darkest, 0 = replace dark with 0, 1 = binary (0 or 1)
	flt darkThresh, midThresh, brightThresh;
	flt threshold;
	if (otsu_thresholds(nim, mode, &darkThresh, &midThresh, &brightThresh, &threshold))
		return 1;
	// printfx("Otsu %g %g %g\n", darkThresh, midThresh, brightThresh);
	// apply otsu
	if (makeBinary == 1)
		return nifti_binarize(nim, threshold);
	return nifti_mask_below_dilate(nim, threshold, (makeBinary == 0));
} // nifti_otsu()

staticx int nifti_unsharp(nifti_image *nim, flt SigmammX, flt SigmammY, flt SigmammZ, flt amount) {
	// https://github.com/afni/afni/blob/699775eba3c58c816d13947b81cf3a800cec606f/src/edt_blur.c
	if ((nim->nvox < 1) || (nim->nx < 2) || (nim->ny < 2) || (nim->nz < 1))
		return 1;
	if (nim->datatype != DT_CALC)
		return 1;
	if (amount == 0.0)
		return 0;
	flt *inimg = (flt *)nim->data;
	void *indat = (void *)nim->data;
	flt mn = INFINITY; // better that inimg[0] in case NaN
	flt mx = -INFINITY;
	for (int i = 0; i < nim->nvox; i++) {
		mn = MIN(mn, inimg[i]);
		mx = MAX(mx, inimg[i]);
	}
	if (mn >= mx)
		return 0; // no variability
	size_t nvox3D = nim->nx * nim->ny * MAX(nim->nz, 1);
	size_t nVol = nim->nvox / nvox3D;
	if ((nvox3D * nVol) != nim->nvox)
		return 1;
	// process each 3D volume independently: reduce memory pressure
	nim->nvox = nvox3D;
	size_t sbytes;
	if (nii_mul_size(nim->nvox, sizeof(flt), &sbytes))
		return 1;
	flt *simg = (flt *)malloc(sbytes); // output image
	if (!simg) { // memset follows immediately, and nim->data is rebound just below
		printfx("unsharp failed to allocate its scratch image\n");
		return 1;
	}
	memset(simg, 0, sbytes);					// zero array
	nim->data = (void *)simg;
	for (int v = 0; v < nVol; v++) {
		xmemcpy(simg, inimg, nim->nvox * sizeof(flt));
		nifti_smooth_gauss(nim, SigmammX, SigmammY, SigmammZ, 2.5); // 2.5: a relatively narrow kernel for speed
		for (int i = 0; i < nim->nvox; i++) {
			// sharpened = original + (original - blurred) * amount
			inimg[i] += (inimg[i] - simg[i]) * amount;
			// keep in original range
			inimg[i] = MAX(inimg[i], mn);
			inimg[i] = MIN(inimg[i], mx);
		}
		inimg += nim->nvox;
	}
	free(simg);
	// return original data
	nim->data = indat;
	nim->nvox = nvox3D * nVol;
	return 0;
} // nifti_unsharp()

staticx int nifti_crop(nifti_image *nim, int tmin, int tsize) {
	if (tsize == 0) {
		printfx("tsize must not be 0\n");
		return 1;
	}
	if (nim->nvox < 1)
		return 1;
	if (nim->datatype != DT_CALC)
		return 1;
	int nvox3D = nim->nx * nim->ny * MAX(nim->nz, 1);
	if ((nvox3D < 1) || ((nim->nvox % nvox3D) != 0))
		return 1;
	int nvol = (nim->nvox / nvox3D); // in
	if (nvol < 2) {
		printfx("crop only appropriate for 4D volumes");
		return 1;
	}
	if (tmin >= nvol) {
		printfx("tmin must be from 0..%d, not %d\n", nvol - 1, tmin);
		return 1;
	}
	int tminVol = MAX(0, tmin);
	int tFinalVol = tminVol + tsize - 1; // e.g. if tmin=0 and tsize=1, tFinal=0
	if (tsize < 0) {
		tFinalVol = INT_MAX;
	}
	tFinalVol = MIN(tFinalVol, nvol - 1);
	if ((tminVol == 0) && (tFinalVol == (nvol - 1)))
		return 0;
	int nvolOut = tFinalVol - tminVol + 1;
	size_t nvoxOut;
	if (nii_mul_size((size_t)nvox3D, (size_t)nvolOut, &nvoxOut))
		return 1;
	flt *imgIn = (flt *)nim->data;
	void *dat = (void *)nii_calloc(nvoxOut, sizeof(flt));
	if (dat == NULL) {
		printfx("crop failed to allocate memory\n");
		return 1;
	}
	flt *imgOut = (flt *)dat;
	imgIn += tminVol * nvox3D;
	xmemcpy(imgOut, imgIn, nvoxOut * sizeof(flt));
	free(nim->data);
	nim->nvox = nvoxOut;
	nim->data = dat;
	if (nvolOut == 1)
		nim->ndim = 3;
	else
		nim->ndim = 4;
	// nim->dim[4] = nvolOut;
	nim->nt = nvolOut;
	nim->nu = 1;
	nim->nv = 1;
	nim->nw = 1;
	return 0;
}

/*staticx void nifti_add2(flt *v, size_t n, flt intercept1) {
	//#pragma omp parallel for
	for (size_t i = 0; i < n; i++)
		v[i] += intercept1;
} //nifti_add()*/

staticx int nifti_rescale(nifti_image *nim, double scale, double intercept) {
	// linear transform of data
	if (nim->nvox < 1)
		return 1;
	flt *f32 = (flt *)nim->data;
	if (intercept == 0.0) {
		if (scale == 1.0)
			return 0; // nothing to do
		nifti_mul(f32, nim->nvox, scale);
		return 0;
	} else if (scale == 1.0) {
		nifti_add(f32, nim->nvox, intercept);
		return 0;
	}
	nifti_fma(f32, nim->nvox, scale, intercept);
	// for (size_t i = 0; i < nim->nvox; i++ )
	//	f32[i] = (f32[i] * scl) + intercept;
	return 0;
}

staticx int nifti_tfceS(nifti_image *nim, double H, double E, int c, int x, int y, int z, double tfce_thresh) {
	if (nim->nvox < 1)
		return 1;
	if (nim->datatype != DT_CALC)
		return 1;
	if ((x < 0) || (x >= nim->nx) || (y < 0) || (y >= nim->ny) || (z < 0) || (z >= nim->nz)) {
		printfx("tfceS x/y/z must be in range 0..%" PRId64 "/0..%" PRId64 "/0..%" PRId64 "\n", nim->nx - 1, nim->ny - 1, nim->nz - 1);
		// MUST return. This used to fall through to the handedness flip and `seed`, then read
		// inimg[seed] out of bounds: `-tfceS 2 0.5 6 -100000 -100000 -100000 0.5` on a 16^3
		// image computes seed = -27,308,800, i.e. a read ~109 MB before the buffer. It did not
		// crash, which is exactly why a diagnostic without a return is worse than no check.
		return 1;
	}
	if (!neg_determ(nim))
		x = nim->nx - x - 1;
	int seed = x + (y * nim->nx) + (z * nim->nx * nim->ny);
	flt *inimg = (flt *)nim->data;
	if (inimg[seed] < H) {
		printfx("it doesn't reach to specified threshold\n");
		return 1;
	}
	size_t nvox3D = nim->nx * nim->ny * nim->nz;
	if (nim->nvox > nvox3D) {
		printfx("tfceS not suitable for 4D data.\n");
		return 1;
	}
	// printf("peak %g\n", inimg[seed]);
	int numk = c;
	if ((c != 6) && (c != 18) && (c != 26)) {
		printfx("suitable values for c are 6, 18 or 26\n");
		numk = 6;
	}
	// set up kernel to search for neighbors. Since we already included sides, we do not worry about A<->P and L<->R wrap
	int32_t *k = (int32_t *)malloc(3 * numk * sizeof(int32_t)); // kernel: offset, x, y
	if (!k) { // written unchecked on the lines below; numk <= 26 so no overflow check needed
		printfx("tfce failed to allocate the neighbour kernel\n");
		return 1;
	}
	int mxDx = 1;														// connectivity 6: faces only
	if (numk == 18)
		mxDx = 2; // connectivity 18: faces+edges
	if (numk == 26)
		mxDx = 3; // connectivity 26: faces+edges+corners
	int j = 0;
	for (int z = -1; z <= 1; z++)
		for (int y = -1; y <= 1; y++)
			for (int x = -1; x <= 1; x++) {
				int dx = abs(x) + abs(y) + abs(z);
				if ((dx > mxDx) || (dx == 0))
					continue;
				k[j] = x + (y * nim->nx) + (z * nim->nx * nim->ny);
				k[j + numk] = x;		// avoid left-right wrap
				k[j + numk + numk] = x; // avoid anterior-posterior wrap
				j++;
			} // for x
	flt mx = (inimg[0]);
	for (size_t i = 0; i < nvox3D; i++)
		mx = MAX((inimg[i]), mx);
	double dh = mx / 100.0;
	if (dh <= 0.0) { // same reference contract as nifti_tfce above; `<= 0` so all-NaN passes
		free(k);
		printfx("ERROR: TFCE failed, please check your file for valid sizes and voxel values.\n");
		printfx("Error: tfce requires a positive deltaT input.\n");
		return 1;
	}

	// Serial, so no oom flag is needed -- but the same crash was here, so it gets the same
	// treatment. `k` is freed first on the error path, as in the parallel twin above.
	size_t obytesS, qbytesS;
	if (nii_mul_size((size_t)nvox3D, sizeof(flt), &obytesS) ||
		nii_mul_size((size_t)nvox3D, sizeof(int32_t), &qbytesS)) {
		free(k);
		printfx("tfceS scratch size overflow\n");
		return 1;
	}
	flt *outimg = (flt *)malloc(obytesS);					  // output image
	int32_t *q = (int32_t *)malloc(qbytesS);				  // queue with untested seed
	uint8_t *vxs = (uint8_t *)malloc((size_t)nvox3D);
	if (!outimg || !q || !vxs) {
		free(outimg);
		free(q);
		free(vxs);
		free(k);
		printfx("tfceS failed to allocate scratch memory\n");
		return 1;
	}
	memset(outimg, 0, obytesS); // zero array
	// for (int i = 0; i < nvox3D; i++)
	//	outimg[i] = 0.0;
	// `(int)` of a NaN or out-of-range double is UNDEFINED (UBSan flags it; arm64 renders it as
	// some value, wasm32 would trap). It is reachable: an ALL-NaN volume gives dh = NaN, which
	// the `dh <= 0` gate above deliberately lets through because fslmaths does. fslmaths then
	// produces an ALL-ZERO image for that input -- i.e. zero steps run -- so match that RESULT
	// deterministically rather than relying on what the cast happens to do. A magnitude guard,
	// per the fast-math rule in AGENTS.md; the normal path (mx/dh == 100) is unaffected.
	double nsteps_d = ceil(mx / dh);
	int n_steps = (nsteps_d >= 1.0 && nsteps_d < 2147483647.0) ? (int)nsteps_d : 0;
	// for (int step=0; step<n_steps; step++) {
	for (int step = n_steps - 1; step >= 0; step--) {
		flt thresh = (step + 1) * dh;
		memset(vxs, 0, nvox3D * sizeof(uint8_t));
		for (int i = 0; i < nvox3D; i++)
			if (inimg[i] >= thresh)
				vxs[i] = 1; // survives, unclustered
		int qlo = 0;
		int qhi = 0;
		q[qhi] = seed;		 // add starting voxel as seed in queue
		vxs[seed] = 0;		 // do not find again!
		while (qhi >= qlo) { // first in, first out queue
			// retire one seed, add 0..6, 0..18 or 0..26 new ones (depending on connectivity)
			for (int j = 0; j < numk; j++) {
				int jj = q[qlo] + k[j];
				if ((jj < 0) || (jj >= nvox3D))
					continue; // voxel in volume
				if (vxs[jj] == 0)
					continue; // already found or did not survive threshold
				int dx = x + k[j + numk];
				if ((dx < 0) || (dx >= nim->nx))
					continue; // wrapped left-right
				int dy = y + k[j + numk + numk];
				if ((dy < 0) || (dy >= nim->ny))
					continue; // wrapped anterior-posterior
				// add new seed:
				vxs[jj] = 0; // do not find again!
				qhi++;
				q[qhi] = jj;
			}
			qlo++;
		} // while qhi >= qlo: continue until all seeds tested
		flt valToAdd = pow(qhi + 1, E) * pow(thresh, H); //"supporting section", Dark Gray in Figure 1
		for (int j = 0; j <= qhi; j++)
			outimg[q[j]] += valToAdd;
		// printf("step %d thresh %g\n", step, outimg[seed]);
		if (outimg[seed] >= tfce_thresh)
			break;
	} // for each step
	if (outimg[seed] < tfce_thresh)
		printfx("it doesn't reach to specified threshold (%g < %g)\n", outimg[seed], tfce_thresh);
	for (size_t i = 0; i < nvox3D; i++)
		if (outimg[i] == 0.0)
			inimg[i] = 0.0;
	free(q);
	free(vxs);
	free(outimg);
	free(k);
	return 0;
}

staticx int nifti_tfce(nifti_image *nim, double H, double E, int c) {
	// https://www.fmrib.ox.ac.uk/datasets/techrep/tr08ss1/tr08ss1.pdf
	if (nim->nvox < 1)
		return 1;
	if (nim->datatype != DT_CALC)
		return 1;
	int nvox3D = nim->nx * nim->ny * nim->nz;
	int nvol = nim->nvox / nvox3D;
	int numk = c;
	if ((c != 6) && (c != 18) && (c != 26)) {
		printfx("suitable values for c are 6, 18 or 26\n");
		numk = 6;
	}
	// set up kernel to search for neighbors. Since we already included sides, we do not worry about A<->P and L<->R wrap
	int32_t *k = (int32_t *)malloc(3 * numk * sizeof(int32_t)); // kernel: offset, x, y
	if (!k) { // written unchecked on the lines below; numk <= 26 so no overflow check needed
		printfx("tfce failed to allocate the neighbour kernel\n");
		return 1;
	}
	int mxDx = 1;														// connectivity 6: faces only
	if (numk == 18)
		mxDx = 2; // connectivity 18: faces+edges
	if (numk == 26)
		mxDx = 3; // connectivity 26: faces+edges+corners
	int j = 0;
	for (int z = -1; z <= 1; z++)
		for (int y = -1; y <= 1; y++)
			for (int x = -1; x <= 1; x++) {
				int dx = abs(x) + abs(y) + abs(z);
				if ((dx > mxDx) || (dx == 0))
					continue;
				k[j] = x + (y * nim->nx) + (z * nim->nx * nim->ny);
				k[j + numk] = x;		// avoid left-right wrap
				k[j + numk + numk] = x; // avoid anterior-posterior wrap
				j++;
			} // for x
// omp notes: here we compute each volume independently.
//  Christian Gaser computes the step loop in parallel, which accelerates 3D cases
//  This code is very quick on 3D, so this does not seem crucial, and avoids critical sections
	// Fail CLOSED on allocation failure, the pattern used five other places in this file
	// (nifti_edt, nifti_dim_reduce, nifti_resize, nifti_unary's edge1 branch, nifti_fillh):
	// signal out of the region with `reduction(| : oom)` and return non-zero. The op loop's
	// `goto fail` frees nim WITHOUT calling nifti_save, so a non-zero return is enough --
	// partially-filtered data is never published, and no snapshot/restore is needed.
	// DEGENERATE INPUT, matching the reference implementation. fslmaths derives its step size
	// as deltaT = max/100 and REJECTS the run when that is not positive, printing
	// "tfce requires a positive deltaT input" and writing NO output (measured: exit 1 on an
	// all-zero and on an all-negative volume, and on a 4D image where only ONE volume is
	// degenerate -- a single bad volume fails the whole operation). Copying the wording is
	// permitted; see the Matthew Webster note in license.txt.
	//
	// The test MUST be `dh <= 0`, NOT `!(dh > 0)`. An ALL-NaN volume gives dh = NaN, and
	// `NaN <= 0` is false, so fslmaths ACCEPTS it (measured: exit 0, output written) -- the
	// stricter spelling would reject it and diverge. Before this, niimath accepted every one
	// of these and then evaluated `(int)ceil(mx / dh)` with dh = 0/100 = 0, i.e. `(int)NaN`:
	// undefined behaviour, which UBSan flags at this line, which arm64 renders as some value
	// and which wasm32 would trap on, and which exited 0 with a file written.
	int oom = 0, baddt = 0;
#pragma omp parallel for reduction(| : oom) reduction(| : baddt)
	for (int vol = 0; vol < nvol; vol++) {
		// identify clusters
		flt *inimg = (flt *)nim->data;
		inimg += vol * nvox3D;
		flt mx = (inimg[0]);
		for (size_t i = 0; i < nvox3D; i++)
			mx = MAX((inimg[i]), mx);
		double dh = mx / 100.0;
		if (dh <= 0.0) { // see the note above: `<= 0`, so an all-NaN volume still passes
			baddt = 1;
			continue;
		}
		size_t obytes, qbytes;
		if (nii_mul_size((size_t)nvox3D, sizeof(flt), &obytes) ||
			nii_mul_size((size_t)nvox3D, sizeof(int32_t), &qbytes)) {
			oom = 1;
			continue;
		}
		flt *outimg = (flt *)malloc(obytes);					  // output image
		int32_t *q = (int32_t *)malloc(qbytes);					  // queue with untested seed
		uint8_t *vxs = (uint8_t *)malloc((size_t)nvox3D);
		if (!outimg || !q || !vxs) {
			free(outimg);
			free(q);
			free(vxs);
			oom = 1;
			continue; // `continue`, never `break`: you may not branch out of a worksharing loop
		}
		memset(outimg, 0, obytes); // zero array
		// for (int i = 0; i < nvox3D; i++)
		//	outimg[i] = 0.0;
		// `(int)` of a NaN or out-of-range double is UNDEFINED (UBSan flags it; arm64 renders it as
		// some value, wasm32 would trap). It is reachable: an ALL-NaN volume gives dh = NaN, which
		// the `dh <= 0` gate above deliberately lets through because fslmaths does. fslmaths then
		// produces an ALL-ZERO image for that input -- i.e. zero steps run -- so match that RESULT
		// deterministically rather than relying on what the cast happens to do. A magnitude guard,
		// per the fast-math rule in AGENTS.md; the normal path (mx/dh == 100) is unaffected.
		double nsteps_d = ceil(mx / dh);
		int n_steps = (nsteps_d >= 1.0 && nsteps_d < 2147483647.0) ? (int)nsteps_d : 0;
		for (int step = 0; step < n_steps; step++) {
			flt thresh = (step + 1) * dh;
			memset(vxs, 0, nvox3D * sizeof(uint8_t));
			for (int i = 0; i < nvox3D; i++)
				if (inimg[i] >= thresh)
					vxs[i] = 1; // survives, unclustered
			int i = 0;
			for (int z = 0; z < nim->nz; z++)
				for (int y = 0; y < nim->ny; y++)
					for (int x = 0; x < nim->nx; x++) {
						if (vxs[i] == 0) {
							i++;
							continue;
						} // voxel did not survive or already clustered
						int qlo = 0;
						int qhi = 0;
						q[qhi] = i;			 // add starting voxel as seed in queue
						vxs[i] = 0;			 // do not find again!
						while (qhi >= qlo) { // first in, first out queue
							// retire one seed, add 0..6, 0..18 or 0..26 new ones (depending on connectivity)
							for (int j = 0; j < numk; j++) {
								int jj = q[qlo] + k[j];
								if ((jj < 0) || (jj >= nvox3D))
									continue; // voxel in volume
								if (vxs[jj] == 0)
									continue; // already found or did not survive threshold
								int dx = x + k[j + numk];
								if ((dx < 0) || (dx >= nim->nx))
									continue; // wrapped left-right
								int dy = y + k[j + numk + numk];
								if ((dy < 0) || (dy >= nim->ny))
									continue; // wrapped anterior-posterior
								// add new seed:
								vxs[jj] = 0; // do not find again!
								qhi++;
								q[qhi] = jj;
							}
							qlo++;
						} // while qhi >= qlo: continue until all seeds tested
						flt valToAdd = pow(qhi + 1, E) * pow(thresh, H); //"supporting section", Dark Gray in Figure 1
						for (int j = 0; j <= qhi; j++)
							outimg[q[j]] += valToAdd;
						i++;
					} // for each voxel
		} // for each step
		for (int i = 0; i < nvox3D; i++)
			inimg[i] = outimg[i];
		free(q);
		free(vxs);
		free(outimg);
	}
	free(k); // freed BEFORE the reports below so no error path leaks it
	if (baddt) {
		printfx("ERROR: TFCE failed, please check your file for valid sizes and voxel values.\n");
		printfx("Error: tfce requires a positive deltaT input.\n");
		return 1;
	}
	if (oom) {
		printfx("tfce failed to allocate thread scratch memory\n");
		return 1;
	}
	return 0;
} // nifti_tfce()

staticx int nifti_grid(nifti_image *nim, double v, int spacing) {
	if ((nim->nvox < 1) || (nim->nx < 2) || (nim->ny < 2))
		return 1;
	if (nim->datatype != DT_CALC)
		return 1;
	size_t nxy = (nim->nx * nim->ny);
	size_t nzt = nim->nvox / nxy;
	flt *f32 = (flt *)nim->data;
	flt fv = v;
#pragma omp parallel for
	for (size_t i = 0; i < nzt; i++) { // for each 2D slices
		size_t so = i * nxy;		   // slice offset
		int z = (i % nim->nz);
		if ((nim->nz > 1) && ((z % spacing) == 0)) { // whole slice is grid
			for (size_t j = 0; j < nxy; j++)
				f32[so++] = fv;
			continue;
		}
		for (size_t y = 0; y < nim->ny; y++)
			for (size_t x = 0; x < nim->nx; x++) {
				if ((x % spacing) == 0)
					f32[so] = fv;
				so++;
			}
		so = i * nxy; // slice offset
		for (size_t y = 0; y < nim->ny; y++)
			for (size_t x = 0; x < nim->nx; x++) {
				if ((y % spacing) == 0)
					f32[so] = fv;
				so++;
			}
	} // for i: each 2D slice
	return 0;
}

staticx int nifti_rem(nifti_image *nim, double v, int isFrac) {
	// remainder (modulo) : fslmaths
	/*fmod(0.45, 2) = 0.45 : 0
fmod(0.9, 2) = 0.9 : 0
fmod(1.35, 2) = 1.35 : 1
fmod(1.8, 2) = 1.8 : 1
fmod(-0.45, 2) = -0.45 : 0
fmod(-0.9, 2) = -0.9 : 0
fmod(-1.35, 2) = -1.35 : -1
fmod(-1.8, 2) = -1.8 : -1
*/
	if (nim->datatype != DT_CALC)
		return 1;
	if (nim->nvox < 1)
		return 1;
	if (v == 0.0) {
		printfx("Exception: '-rem 0' does not make sense\n");
		return 1;
	}
	flt fv = v;
	flt *f32 = (flt *)nim->data;
	if (isFrac) {
		for (size_t i = 0; i < nim->nvox; i++)
			f32[i] = fmod(f32[i], fv);
	} else {
		for (size_t i = 0; i < nim->nvox; i++) {
			// printf("fmod(%g, %g) = %g : %g\n", f32[i], fv, fmod(f32[i],fv), trunc(fmod(f32[i],fv)) );
			f32[i] = trunc(fmod(f32[i], fv));
		}
	}
	return 0;
}

staticx int nifti_thr(nifti_image *nim, double v, int modifyBrightVoxels, float newIntensity) {
	if (nim->nvox < 1)
		return 1;
	if (nim->datatype == DT_CALC) {
		flt fv = v;
		flt *f32 = (flt *)nim->data;
		if (modifyBrightVoxels) {
			for (size_t i = 0; i < nim->nvox; i++)
				if (f32[i] > fv)
					f32[i] = newIntensity;

		} else {
			for (size_t i = 0; i < nim->nvox; i++)
				if (f32[i] < fv)
					f32[i] = newIntensity;
		}
		return 0;
	}
	printfx("nifti_thr: Unsupported datatype %d\n", nim->datatype);
	return 1;
} // nifti_thr()

staticx int nifti_max(nifti_image *nim, double v, int useMin) {
	if (nim->nvox < 1)
		return 1;
	if (nim->datatype == DT_CALC) {
		flt fv = v;
		flt *f32 = (flt *)nim->data;
		if (useMin) {
			for (size_t i = 0; i < nim->nvox; i++)
				f32[i] = fmin(f32[i], fv);

		} else {
			for (size_t i = 0; i < nim->nvox; i++)
				f32[i] = fmax(f32[i], fv);
		}
		return 0;
	}
	printfx("nifti_max: Unsupported datatype %d\n", nim->datatype);
	return 1;
} // nifti_max()

staticx int nifti_inm(nifti_image *nim, double M) {
	// https://www.jiscmail.ac.uk/cgi-bin/webadmin?A2=fsl;bf9d21d2.1610
	// With '-inm <value>', every voxel in the input volume is multiplied by <value> / M
	//  where M is the mean across all voxels.
	// n.b.: regardless of description, mean appears to only include voxels > 0
	if (nim->nvox < 1)
		return 1;
	if (nim->datatype != DT_CALC)
		return 1;
	nvox_t nvox3D = (nvox_t)nim->nx * nim->ny * MAX(nim->nz, 1);
	if ((nvox3D < 1) || ((nim->nvox % nvox3D) != 0))
		return 1;
	nvox_t nvol = (nvox_t)(nim->nvox / nvox3D);
	flt *f32 = (flt *)nim->data;
#pragma omp parallel for
	for (nvox_t v = 0; v < nvol; v++) {
		nvox_t vi = v * nvox3D;
		double sum = 0.0;
#define gt0
#ifdef gt0
		nvox_t n = 0;
		for (nvox_t i = 0; i < nvox3D; i++) {
			if (f32[vi + i] > 0.0f) {
				n++;
				sum += f32[vi + i];
			}
		}
		if (sum == 0.0)
			continue;
		double ave = sum / n;
#else
		for (nvox_t i = 0; i < nvox3D; i++)
			sum += f32[vi + i];
		if (sum == 0.0)
			continue;
		double ave = sum / nvox3D;
#endif
		// printf("%g %g\n", ave, M);
		flt scale = M / ave;
		for (nvox_t i = 0; i < nvox3D; i++)
			f32[vi + i] *= scale;
	}
	return 0;
} // nifti_inm()

staticx int nifti_ing(nifti_image *nim, double M) {
	// https://www.jiscmail.ac.uk/cgi-bin/webadmin?A2=fsl;bf9d21d2.1610
	// With '-inm <value>', every voxel in the input volume is multiplied by <value> / M
	//  where M is the mean across all voxels.
	// n.b.: regardless of description, mean appears to only include voxels > 0
	if (nim->nvox < 1)
		return 1;
	if (nim->datatype != DT_CALC)
		return 1;
	flt *f32 = (flt *)nim->data;
	double sum = 0.0;
	nvox_t n = 0;
	for (size_t i = 0; i < nim->nvox; i++) {
		if (f32[i] > 0.0f) {
			n++;
			sum += f32[i];
		}
	}
	if (sum == 0)
		return 0;
	double ave = sum / n;
	flt scale = M / ave;
#pragma omp parallel for
	for (size_t i = 0; i < nim->nvox; i++)
		f32[i] *= scale;
	return 0;
} // nifti_ing()

// Comparator-free selection/sort. The C qsort() takes a function-pointer
// comparator called once per comparison; under WASM that is a call_indirect per
// comparison — a severe penalty, and these run per-voxel (median/percentile
// filters, temporal reductions). select_kth_flt returns the k-th smallest in O(n)
// (3-way quickselect, stays O(n) with many equal voxels); isort_flt is an
// insertion sort for small arrays that need full order (e.g. modal dilation).
// Both give the same values as qsort (value sort), so output is byte-identical.
staticx flt select_kth_flt(flt *a, int n, int k) {
	if (n < 1) return 0;
	if (k < 0) k = 0; else if (k >= n) k = n - 1;
	int lo = 0, hi = n - 1;
	while (lo < hi) {
		flt pivot = a[lo + ((hi - lo) >> 1)];
		int lt = lo, gt = hi, i = lo;
		while (i <= gt) {
			if (a[i] < pivot) { flt t = a[lt]; a[lt++] = a[i]; a[i++] = t; }
			else if (a[i] > pivot) { flt t = a[gt]; a[gt--] = a[i]; a[i] = t; }
			else i++;
		}
		if (k < lt) hi = lt - 1; else if (k > gt) lo = gt + 1; else break;
	}
	return a[k];
}
staticx void isort_flt(flt *a, int n) {
	for (int i = 1; i < n; i++) {
		flt v = a[i]; int j = i - 1;
		while (j >= 0 && a[j] > v) { a[j + 1] = a[j]; j--; }
		a[j + 1] = v;
	}
}

staticx void dtrend(flt *xx, int npt, int pt0) {
	// linear detrend, first point is set to zero
	//  if pt0=0 then mean is zero, pt0=1 then first point is zero, if pt0=2 final point is zero
	double t1, t3, t10, x0, x1;
	int ii;
	if (npt < 2 || xx == NULL)
		return;
	x0 = xx[0];
	x1 = 0.0;
	for (ii = 1; ii < npt; ii++) {
		x0 += xx[ii];
		x1 += xx[ii] * ii;
	}
	t1 = npt * x0;
	t3 = 1.0 / npt;
	t10 = npt * npt;
	double f0 = (double)(2.0 / (npt + 1.0) * t3 * (2.0 * t1 - 3.0 * x1 - x0));
	double f1 = (double)(-6.0 / (t10 - 1.0) * t3 * (-x0 - 2.0 * x1 + t1));
	// printf("%.8g %.8g %g\n", f0, f1, xx[0]);
	if (pt0 == 1)
		f0 = xx[0];
	if (pt0 == 2)
		f0 = xx[npt - 1] - (f1 * (npt - 1));
	for (ii = 0; ii < npt; ii++)
		xx[ii] -= (f0 + f1 * ii);
} // dtrend()

staticx int nifti_detrend_linear(nifti_image *nim) {
	if (nim->datatype != DT_CALC)
		return 1;
	size_t nvox3D = nim->nx * nim->ny * MAX(1, nim->nz);
	if (nvox3D < 1)
		return 1;
	int nvol = nim->nvox / nvox3D;
	if ((nvox3D * nvol) != nim->nvox)
		return 1;
	if (nvol < 2) {
		printfx("detrend requires a 4D image with at least three volumes\n");
		return 1;
	}
	flt *img = (flt *)nim->data;
	// The scratch is PER THREAD, not per voxel. It used to be malloc/free'd inside the loop,
	// i.e. once for every voxel -- millions of allocator round-trips inside a parallel region,
	// which is both contention and the reason a NULL return was plausible at all. Hoisting is
	// safe because `data` carries NO state between voxels: the load loop below writes all
	// `nvol` elements before dtrend() reads any of them, so reuse is unobservable and the
	// output is bit-identical (verified byte-equal at -p 1 and -p 8, float32 and float64).
	size_t scratchBytes;
	if (nii_mul_size((size_t)nvol, sizeof(flt), &scratchBytes)) {
		printfx("detrend scratch size overflow\n");
		return 1;
	}
	int oom = 0;
#pragma omp parallel reduction(| : oom)
	{
		flt *data = (flt *)malloc(scratchBytes);
		if (!data)
			oom = 1;
#pragma omp for
		for (size_t i = 0; i < nvox3D; i++) {
			if (!data)
				continue; // `continue`, never `break`: cannot branch out of a worksharing loop
			// load one voxel across all timepoints
			int j = 0;
			for (size_t v = i; v < nim->nvox; v += nvox3D) {
				data[j] = img[v];
				j++;
			}
			// detrend
			dtrend(data, nvol, 0);
			// save one voxel across all timepoints
			j = 0;
			for (size_t v = i; v < nim->nvox; v += nvox3D) {
				img[v] = data[j];
				j++;
			}
		}
		free(data);
	}
	if (oom) {
		printfx("detrend failed to allocate thread scratch memory\n");
		return 1;
	}
	return 0;
} // nifti_detrend_linear()


staticx int nifti_bptf(nifti_image *nim, double hp_sigma, double lp_sigma, int demean) {
	// Spielberg Matlab code: https://cpb-us-w2.wpmucdn.com/sites.udel.edu/dist/7/4542/files/2016/09/fsl_temporal_filt-15sywxn.m
	// 5.0.7 highpass temporal filter removes the mean component https://fsl.fmrib.ox.ac.uk/fsl/fslwiki/WhatsNew#anchor1
	//  http://www.fast.u-psud.fr/ezyfit/html/ezfit.html
	// gauss fitting functions: y = a*exp(-(x-x0)^2/(2*s^2))
	//  regression formula (https://www.mathsisfun.com/data/least-squares-regression.html) modulated by weight
	if (nim->datatype != DT_CALC)
		return 1;
	if ((hp_sigma <= 0) && (lp_sigma <= 0))
		return 0;
	size_t nvox3D = nim->nx * nim->ny * MAX(1, nim->nz);
	if (nvox3D < 1)
		return 1;
	int nvol = nim->nvox / nvox3D;
	if ((nvox3D * nvol) != nim->nvox)
		return 1;
	if (nvol < 1) {
		printfx("bptf requires 4D datasets\n");
		return 1;
	}
	// All reusables start NULL so ONE free(NULL)-safe cleanup path can serve every exit. They
	// used to be uninitialised and unchecked, and each group is written through on the very
	// next lines (hp0[k] = ..., hpStart[v] = ...), so an allocation failure wrote through a
	// wild pointer. The per-thread scratch guard added earlier does NOT cover these -- they are
	// allocated serially, before the parallel region.
	// ALL TEN reusables are declared and NULL-initialised HERE, above every `goto bptf_done`.
	// This is not tidiness. When the low-pass five were declared further down, the high-pass
	// block's gotos jumped FORWARD OVER their initialisers -- legal C, but it leaves those
	// pointers INDETERMINATE, and `bptf_done` then calls free() on them. Clang correctly treats
	// that path as UB-unreachable and DELETED BOTH HIGH-PASS GUARDS from the optimised build:
	// verified by disassembly, and at runtime `-bptf 400000000 -1` allocated 19.2 GB and exited
	// 0 instead of being rejected. Never move a declaration below a goto that targets the
	// cleanup label.
	int *hpStart = NULL, *hpEnd = NULL;
	double *hpSumX = NULL, *hpDenom = NULL, *hpSumWt = NULL, *hp = NULL, *hp0 = NULL;
	int *lpStart = NULL, *lpEnd = NULL;
	double *lpSumWt = NULL, *lp = NULL, *lp0 = NULL;
	if (hp_sigma > 0) { // initialize high-pass reusables
		// Spielberg's code uses 8*sigma, does not match current fslmaths:
		// tested with fslmaths freq4d -bptf 10 -1 nhp
		// cutoff ~3: most difference: 4->0.0128902 3->2.98023e-08 2->-0.0455322 1->0.379412
		// Guard the DOUBLE, then convert: `(int)` of a NaN or out-of-range double is undefined,
		// and this ran before its own range test. `!(x >= 0 && x <= lim)` also rejects NaN.
		double cutoffhp_d = hp_sigma * 3;										   // confirmed by Taylor Hanyik
		if (!(cutoffhp_d >= 0.0 && cutoffhp_d <= (double)(INT_MAX / 2 - 1)))
			goto bptf_done;
		int cutoffhp = (int)cutoffhp_d;
		hp = (double *)malloc(((size_t)cutoffhp + 1 + (size_t)cutoffhp) * sizeof(double)); //-cutoffhp..+cutoffhp
		hpStart = (int *)malloc((size_t)nvol * sizeof(int));
		hpEnd = (int *)malloc((size_t)nvol * sizeof(int));
		hpSumX = (double *)malloc((size_t)nvol * sizeof(double));
		hpDenom = (double *)malloc((size_t)nvol * sizeof(double)); // N*Sum(x^2) - (Sum(x))^2
		hpSumWt = (double *)malloc((size_t)nvol * sizeof(double)); // sum of weight, N
		if (!hp || !hpStart || !hpEnd || !hpSumX || !hpDenom || !hpSumWt) // ONE test for the group
			goto bptf_done;
		hp0 = hp + cutoffhp;													   // convert from 0..(2*cutoffhp) to -cutoffhp..+cutoffhp
		for (int k = -cutoffhp; k <= cutoffhp; k++)								   // for each index in kernel
			hp0[k] = exp(-sqr(k) / (2 * sqr(hp_sigma)));
		for (int v = 0; v < nvol; v++) {
			// linear regression with "gauss" fitting
			hpStart[v] = MAX(0, v - cutoffhp);
			hpEnd[v] = MIN(nvol - 1, v + cutoffhp);
			double sumX = 0.0;
			double sumX2 = 0.0;
			double sumWt = 0.0;
			for (int k = hpStart[v]; k <= hpEnd[v]; k++) { // for each index in kernel
				int x = k - v;
				double wt = hp0[x]; // kernel weight
				sumX += wt * x;
				sumX2 += wt * x * x;
				sumWt += wt;
			}
			hpSumX[v] = sumX;
			hpDenom[v] = (sumWt * sumX2) - sqr(sumX); // N*Sum(x^2) - (Sum(x))^2
			if (hpDenom[v] == 0.0)
				hpDenom[v] = 1.0;		   // should never happen, x is known index
			hpDenom[v] = 1.0 / hpDenom[v]; // use reciprocal so we can use faster multiplication later
			hpSumWt[v] = sumWt;
		} // for each volume
	} // high-pass reusables
	// low-pass AFTER high-pass: fslmaths freq4d -bptf 45 5 fbp
	if (lp_sigma > 0) { // initialize low-pass reusables
		// simple Gaussian blur in time domain
		// freq4d -bptf -1 5 flp
		//  fslmaths rest -bptf -1 5 flp
		//  3->0.00154053 4->3.5204e-05 5->2.98023e-07, 6->identical
		//  Spielberg's code uses 8*sigma, so we will use that, even though precision seems excessive
		double cutofflp_d = (lp_sigma * 20) + 2;								   // confirmed by Taylor Hanyik
		if (!(cutofflp_d >= 0.0 && cutofflp_d <= (double)(INT_MAX / 2 - 1)))
			goto bptf_done;
		int cutofflp = (int)cutofflp_d;
		lp = (double *)malloc(((size_t)cutofflp + 1 + (size_t)cutofflp) * sizeof(double)); //-cutofflp..+cutofflp
		lpStart = (int *)malloc((size_t)nvol * sizeof(int));
		lpEnd = (int *)malloc((size_t)nvol * sizeof(int));
		lpSumWt = (double *)malloc((size_t)nvol * sizeof(double)); // sum of weight, N
		if (!lp || !lpStart || !lpEnd || !lpSumWt) // ONE test for the group
			goto bptf_done;
		lp0 = lp + cutofflp;													   // convert from 0..(2*cutofflp) to -cutofflp..+cutofflp
		for (int k = -cutofflp; k <= cutofflp; k++)								   // for each index in kernel
			lp0[k] = exp(-sqr(k) / (2 * sqr(lp_sigma)));
		for (int v = 0; v < nvol; v++) {
			lpStart[v] = MAX(0, v - cutofflp);
			lpEnd[v] = MIN(nvol - 1, v + cutofflp);
			double sumWt = 0.0;
			for (int k = lpStart[v]; k <= lpEnd[v]; k++) // for each index in kernel
				sumWt += lp0[k - v];					 // kernel weight
			if (sumWt == 0.0)
				sumWt = 1.0;		  // will never happen
			lpSumWt[v] = 1.0 / sumWt; // use reciprocal so we can use faster multiplication later
		} // for each volume
	} // low-pass reusables
	// https://www.jiscmail.ac.uk/cgi-bin/webadmin?A2=FSL;5b8cace9.0902
	// if TR=2s and 100 second cutoff is requested choose "-bptf 50 -1"
	// The 'cutoff' is defined as the FWHM of the filter, so if you ask for
	// 100s that means 50 Trs, so the sigma, or HWHM, is 25 TRs.
	//  -bptf <hp_sigma> <lp_sigma>
	flt *img = (flt *)nim->data;
	// PER THREAD, not per voxel -- this used to be TWO malloc/free pairs for every voxel inside
	// the parallel region. Hoisting is safe because neither buffer carries state between
	// voxels: `imgIn` is fully rewritten by the load loop below, and `imgOut` is fully written
	// by whichever filter branch runs -- the function returns early above when hp_sigma and
	// lp_sigma are both <= 0, and each branch assigns imgOut[v] for every v in [0, nvol).
	// So no stale element can survive into a later voxel. Verified byte-equal at -p 1 and -p 8
	// in float32 and float64; a thread-count difference is exactly what a bad hoist produces.
	size_t scratchBytes;
	if (nii_mul_size((size_t)nvol, sizeof(flt), &scratchBytes)) {
		printfx("bptf scratch size overflow\n");
		goto bptf_done;
	}
	int oom = 0;
#pragma omp parallel reduction(| : oom)
	{
		flt *imgIn = (flt *)malloc(scratchBytes);
		flt *imgOut = (flt *)malloc(scratchBytes);
		if (!imgIn || !imgOut)
			oom = 1;
#pragma omp for
	for (size_t i = 0; i < nvox3D; i++) {
		if (!imgIn || !imgOut)
			continue; // `continue`, never `break`: cannot branch out of a worksharing loop
		int j = 0;
		for (size_t v = i; v < nim->nvox; v += nvox3D) {
			imgIn[j] = img[v];
			j++;
		}
		if (hp_sigma > 0) {
			double sumOut = 0.0;
			for (int v = 0; v < nvol; v++) { // each volume
				double sumY = 0.0;
				double sumXY = 0.0;
				for (int k = hpStart[v]; k <= hpEnd[v]; k++) { // for each index in kernel
					int x = k - v;
					double wt = hp0[x];
					flt y = imgIn[k];
					sumY += wt * y;
					sumXY += wt * x * y;
				}
				double n = hpSumWt[v];
				double m = ((n * sumXY) - (hpSumX[v] * sumY)) * hpDenom[v]; // slope
				double b = (sumY - (m * hpSumX[v])) / n;					// intercept
				imgOut[v] = imgIn[v] - b;
				sumOut += imgOut[v];
			} // for each volume
			//"fslmaths -bptf removes timeseries mean (for FSL 5.0.7 onward)" n.b. except low-pass
			double mean = sumOut / (double)nvol; // de-mean AFTER high-pass
			if (demean) {
				for (int v = 0; v < nvol; v++) // each volume
					imgOut[v] -= mean;
			}
		} // hp_sigma > 0
		if (lp_sigma > 0) { // low pass does not de-mean data
			// if BOTH low-pass and high-pass, apply low pass AFTER high pass:
			//  fslmaths freq4d -bptf 45 5 fbp
			//  difference 1.86265e-08
			// still room for improvement:
			//  fslmaths /Users/chris/src/rest -bptf 45 5 fbp
			//  r=1.0 identical voxels 73% max difference 0.000488281
			if (hp_sigma > 0)
				xmemcpy(imgIn, imgOut, nvol * sizeof(flt));
			for (int v = 0; v < nvol; v++) { // each volume
				double sum = 0.0;
				for (int k = lpStart[v]; k <= lpEnd[v]; k++) // for each index in kernel
					sum += imgIn[k] * lp0[k - v];
				imgOut[v] = sum * lpSumWt[v];
			} // for each volume
		} // lp_sigma > 0
		// write filtered data
		j = 0;
		for (size_t v = i; v < nim->nvox; v += nvox3D) {
			img[v] = imgOut[j];
			j++;
		}
	}
		free(imgIn);
		free(imgOut);
	}
	// Freed flat, matching bptf_done: every reusable is NULL-initialised and free(NULL) is safe.
	free(hp); free(hpStart); free(hpEnd); free(hpSumX); free(hpDenom); free(hpSumWt);
	free(lp); free(lpStart); free(lpEnd); free(lpSumWt);
	// The reusables above are freed FIRST so the oom path cannot leak them.
	if (oom) {
		printfx("bptf failed to allocate thread scratch memory\n");
		return 1;
	}
	return 0;
bptf_done: // ONE cleanup path for every failure: bad sigma, allocation, or scratch overflow.
	// Deliberately NOT guarded by hp_sigma/lp_sigma: a jump out of the high-pass block reaches
	// here with the low-pass pointers merely NULL (they are initialised at the top, which is
	// what makes this label safe at all -- see the note there), and a sigma-guarded free would
	// have to reason about which groups ran. free(NULL) is defined, so free flat.
	free(hp); free(hpStart); free(hpEnd); free(hpSumX); free(hpDenom); free(hpSumWt);
	free(lp); free(lpStart); free(lpEnd); free(lpSumWt);
	printfx("bptf: filter setup failed (sigma out of range, or out of memory)\n");
	return 1;
} // nifti_bptf()

staticx int nifti_demean(nifti_image *nim) {
	if (nim->datatype != DT_CALC)
		return 1;
	size_t nvox3D = nim->nx * nim->ny * MAX(1, nim->nz);
	if (nvox3D < 1)
		return 1;
	int nvol = nim->nvox / nvox3D;
	if ((nvox3D * nvol) != nim->nvox)
		return 1;
	if (nvol < 1) {
		printfx("demean requires 4D datasets\n");
		return 1;
	}
	flt *img = (flt *)nim->data;
#pragma omp parallel for
	for (size_t i = 0; i < nvox3D; i++) {
		double sum = 0.0;
		for (size_t v = i; v < nim->nvox; v += nvox3D)
			sum += img[v];
		double mean = sum / nvol;
		for (size_t v = i; v < nim->nvox; v += nvox3D)
			img[v] -= mean;
	}
	return 0;
} // nifti_demean()

staticx int nifti_dim_reduce(nifti_image *nim, enum eDimReduceOp op, int dim, int percentage) {
	// e.g. nifti_dim_reduce(nim, Tmean, 4) reduces 4th dimension, saving mean
	// int nReduce = nim->dim[dim];
	// Validate the reduced dimension in the wide header type BEFORE narrowing to int nReduce
	// (the per-voxel scratch/index interfaces are int-sized). A NIfTI-2 axis can exceed INT_MAX.
	int64_t reduceWide = 0;
	if (dim == 1)
		reduceWide = nim->nx;
	else if (dim == 2)
		reduceWide = nim->ny;
	else if (dim == 3)
		reduceWide = nim->nz;
	else if (dim == 4)
		reduceWide = nim->nt;
	if (reduceWide > INT_MAX) {
		printfx("dimension %d too large to reduce (%lld > INT_MAX)\n", dim, (long long)reduceWide);
		return 1;
	}
	int nReduce = (int)reduceWide;
	if ((nReduce <= 1) || (dim < 1) || (dim > 4))
		return 0; // nothing to reduce, fslmaths does not generate an error
	if ((nim->nvox < 1) || (nim->nx < 1) || (nim->ny < 1) || (nim->nz < 1))
		return 1;
	// size_t nvox3D = nim->nx * nim->ny * nim->nz;
	// int nvol = nim->nvox / nvox3D;
	// if ((nvox3D * nvol) != nim->nvox) return 1;
	if (nim->datatype != DT_CALC)
		return 1;
	if (nim->ndim > 4)
		printfx("dimension reduction collapsing %" PRId64 "D into to 4D\n", nim->ndim);
	int dims[8], indims[8];
	for (int i = 0; i < 8; i++)
		dims[i] = 0;
	dims[1] = nim->nx;
	dims[2] = nim->ny;
	dims[3] = nim->nz;
	// for (int i = 0; i < 4; i++)
	//	dims[i] = MAX(nim->dim[i], 1);
	// XYZT limits to 4 dimensions, so collapse dims [4,5,6,7]
	// products are nvox_t: a huge 3D volume (or huge total nvox) overflows int here
	nvox_t nvox3D_in = (nvox_t)dims[1] * dims[2] * dims[3];
	if (nvox3D_in < 1)
		return 1;
	nvox_t nvol_in = (nvox_t)(nim->nvox / nvox3D_in);
	if (nvol_in < 1 || nvol_in > INT_MAX)
		return 1; // the reduction scratch/index interfaces retain int-sized nReduce
	dims[4] = (int)nvol_in;
	for (int i = 5; i < 8; i++)
		dims[i] = 1;
	for (int i = 0; i < 8; i++)
		indims[i] = dims[i];
	if ((nvox3D_in * dims[4]) != nim->nvox)
		return 1; // e.g. data in dim 5..7!
	dims[dim] = 1;
	if (dim == 4)
		dims[0] = 3; // reduce 4D to 3D
	size_t nvox = (size_t)dims[1] * dims[2] * dims[3] * dims[4];
	flt *i32 = (flt *)nim->data;
	void *dat = (void *)nii_calloc(nvox, sizeof(flt));
	if (dat == NULL) {
		printfx("dim reduce failed to allocate memory\n");
		return 1;
	}
	flt *o32 = (flt *)dat;
	nvox_t collapseStep; // e.g. if we collapse 4th dimension, we will collapse across voxels separated by X*Y*Z
	if (dim == 1)
		collapseStep = 1; // collapse by columns
	else if (dim == 2)
		collapseStep = indims[1]; // collapse by rows
	else if (dim == 3)
		collapseStep = (nvox_t)indims[1] * indims[2]; // collapse by slices
	else
		collapseStep = (nvox_t)indims[1] * indims[2] * indims[3]; // collapse by volumes
	nvox_t xy = (nvox_t)dims[1] * dims[2];
	nvox_t xyz = xy * dims[3];
	if ((op == Tmedian) || (op == Tstd) || (op == Tperc) || (op == Tar1)) {
		// for even number of items, two options for median, consider 4 volumes ranked
		//  meam of 2nd and 3rd: problem one can return values not in data
		//  2nd value. Representative
		// here we use the latter approach
		// int itm = ((nReduce-1) * 0.5);
		int itm = (nReduce * 0.5); // seems correct tested with odd and even number of volumes
		if (op == Tperc) {
			double frac = ((double)percentage) / 100.0;
			// itm = ((nReduce-1) * frac);
			itm = ((nReduce)*frac);
			itm = MAX(itm, 0);
			itm = MIN(itm, nReduce - 1);
		}
		/* One scratch buffer per ACTUAL worker. Cap the requested team by the output size: a
		   1x1x1xlarge-T reduction has one output voxel and must not allocate the time series once
		   for every configured CPU. */
		size_t scratchBytes = 0;
		if (nii_mul_size((size_t)nReduce, sizeof(flt), &scratchBytes)) {
			free(dat);
			printfx("dim reduce scratch size overflow\n");
			return 1;
		}
		int nReduceThreads = 1;
#if defined(_OPENMP)
		nReduceThreads = MIN(omp_get_max_threads(), (int)MIN(nvox, (size_t)INT_MAX));
		nReduceThreads = MAX(1, nReduceThreads);
#endif
		int oom = 0;
#pragma omp parallel num_threads(nReduceThreads) reduction(| : oom)
		{
			flt *vxls = (flt *)malloc(scratchBytes);
			if (!vxls)
				oom = 1;
#pragma omp for
			for (size_t i = 0; i < nvox; i++) {
				if (!vxls)
					continue;
				size_t inPos = i;
				if (dim < 4) {		   // i is in output space, convert to input space, allows single loop for OpenMP
					nvox_t T = (i / xyz); // volume
					nvox_t r = i % (xyz);
					nvox_t Z = (r / xy); // slice
					r = r % (xy);
					nvox_t Y = (r / dims[1]); // row
					nvox_t X = r % dims[1];
					inPos = X + (Y * indims[1]) + (Z * (nvox_t)indims[1] * indims[2]) + (T * (nvox_t)indims[1] * indims[2] * indims[3]);
				}
				for (int v = 0; v < nReduce; v++) {
					vxls[v] = i32[inPos];
					inPos += collapseStep;
				}
				if ((op == Tstd) || (op == Tar1)) {
				// computed in cache, far fewer operations than Welford
				// note 64-bit double precision even if 32-bit DT_CALC
				// neither precision gives identical results
				//  double precision attenuates catastrophic cancellation
				double sum = 0.0;
				for (int v = 0; v < nReduce; v++)
					sum += vxls[v];
				double mean = sum / nReduce;
				double sumSqr = 0.0;
				for (int v = 0; v < nReduce; v++)
					sumSqr += sqr(vxls[v] - mean);
				if (op == Tstd)
					o32[i] = sqrt(sumSqr / (nReduce - 1));
				else { // Tar1
					if (sumSqr == 0.0) {
						o32[i] = 0.0;
						continue; // per-worker scratch is reused, not freed per voxel
					}
					for (int v = 0; v < nReduce; v++)
						vxls[v] = vxls[v] - mean; // demean
					double r = 0.0;
					for (int v = 1; v < nReduce; v++)
						r += (vxls[v] * vxls[v - 1]) / sumSqr;
					o32[i] = r;
				}
				} else { // Tperc or Tmedian
					o32[i] = select_kth_flt(vxls, nReduce, itm); // was qsort+index
				}
			} // for i: each voxel
			free(vxls);
		}
		if (oom) {
			free(dat);
			printfx("dim reduce failed to allocate memory\n");
			return 1;
		}
	} else {
#pragma omp parallel for
		for (size_t i = 0; i < nvox; i++) {
			size_t inPos = i;	   // ok if dim==4
			if (dim < 4) {		   // i is in output space, convert to input space, allows single loop for OpenMP
				nvox_t T = (i / xyz); // volume
				nvox_t r = i % (xyz);
				nvox_t Z = (r / xy); // slice
				r = r % (xy);
				nvox_t Y = (r / dims[1]); // row
				nvox_t X = r % dims[1];
				inPos = X + (Y * indims[1]) + (Z * (nvox_t)indims[1] * indims[2]) + (T * (nvox_t)indims[1] * indims[2] * indims[3]);
			}
			double sum = 0.0;
			flt mx = i32[inPos];
			flt mn = mx;
			int mxn = 0;
			// flt sd = 0.0;
			// flt mean = 0.0;
			for (int v = 0; v < nReduce; v++) {
				flt f = i32[inPos];
				sum += f;
				if (f > mx) {
					mx = f;
					mxn = v;
				}
				mn = MIN(mn, f);
				// Welford https://en.wikipedia.org/wiki/Algorithms_for_calculating_variance
				//  2-pass method faster
				// flt delta = f - mean;
				// mean = mean + delta / (v+1);
				// sd = sd + delta*(f- mean);
				inPos += collapseStep;
			}
			if (op == Tmean)
				o32[i] = sum / nReduce; // mean
			else if (op == Tsum)
				o32[i] = sum;
			else if (op == Tmax)
				o32[i] = mx; // max
			else if (op == Tmaxn)
				o32[i] = mxn; // maxn
			else if (op == Tmin)
				o32[i] = mn; // min
		}
	} // if opel
	nim->nvox = nvox;
	// for (int i = 0; i < 4; i++)
	//	nim->dim[i] = dims[i];
	nim->ndim = dims[0];
	nim->nx = dims[1];
	nim->ny = dims[2];
	nim->nz = dims[3];
	nim->nt = dims[4];
	nim->nu = dims[5];
	nim->nv = dims[6];
	nim->nw = dims[7];
	free(nim->data);
	nim->data = dat;
	return 0;
} // nifti_dim_reduce()

staticx int *make_kernel_gauss(nifti_image *nim, int *nkernel, double sigmamm) {
	sigmamm = fabs(sigmamm);
	if (sigmamm == 0.0)
		return NULL;
	double mmCutoff = sigmamm * 6.0; // maximum extent
	int x = (2 * floor(mmCutoff / nim->dx)) + 1;
	int y = (2 * floor(mmCutoff / nim->dy)) + 1;
	int z = (2 * floor(mmCutoff / nim->dz)) + 1;
	int xlo = (int)(-x / 2);
	int ylo = (int)(-y / 2);
	int zlo = (int)(-z / 2);
// betterthanfsl
//  fsl computes gaussian for all values in cube
//  from first principles, a spherical filter has less bias
//  since weighting is very low at these edge voxels, it has little impact on
//  "-fmean", however with other filters like "dilM", fsl's solution works like
//  a "box" filter, not a "sphere" filter
//  default is to clone fsl
#ifdef betterthanfsl // true sphere at cutouff
	// first pass: determine number of surviving voxels (n)
	int n = 0;
	for (int zi = zlo; zi < (zlo + z); zi++)
		for (int yi = ylo; yi < (ylo + y); yi++)
			for (int xi = xlo; xi < (xlo + x); xi++) {
				flt dx = (xi * nim->dx);
				flt dy = (yi * nim->dy);
				flt dz = (zi * nim->dz);
				flt dist = sqrt(dx * dx + dy * dy + dz * dz);
				if (dist > mmCutoff)
					continue;
				n++;
			}
	*nkernel = n;
	int kernelWeight = (int)((double)INT_MAX / (double)n);		 // requires <limits.h>
	// Size is USER-DRIVEN: `-kernel gauss 100` on a 2 mm image gives n = 601^3, a 3.5 GB
	// request. Both buffers were written through unchecked on the lines below. `n * 4` is also
	// computed in int and overflows above n = 536,870,911, so the product is done in size_t.
	size_t kbytes, wbytes;
	if (n < 1 || nii_mul_size((size_t)n * 4, sizeof(int), &kbytes) ||
		nii_mul_size((size_t)n, sizeof(double), &wbytes))
		return NULL;
	int *kernel = (int *)malloc(kbytes);	 // 4 values: offset, xpos, ypos, weight
	double *wt = (double *)malloc(wbytes); // weight: temporary
	if (!kernel || !wt) { // the caller already handles a NULL return
		free(kernel);
		free(wt);
		return NULL;
	}
	// second pass: fill surviving voxels
	int i = 0;
	double expd = 2.0 * sigmamm * sigmamm;
	for (int zi = zlo; zi < (zlo + z); zi++)
		for (int yi = ylo; yi < (ylo + y); yi++)
			for (int xi = xlo; xi < (xlo + x); xi++) {
				flt dx = (xi * nim->dx);
				flt dy = (yi * nim->dy);
				flt dz = (zi * nim->dz);
				flt dist = sqrt(dx * dx + dy * dy + dz * dz);
				if (dist > mmCutoff)
					continue;
				kernel[i] = xi + (yi * nim->nx) + (zi * nim->nx * nim->ny);
				kernel[i + n] = xi;		// left-right wrap detection
				kernel[i + n + n] = yi; // anterior-posterior wrap detection
				// kernel[i+n+n+n] = kernelWeight; //kernel height
				wt[i] = exp(-1.0 * (dist * dist) / expd);
				i++;
			}
#else
	int n = x * y * z;
	*nkernel = n;
	int *kernel = (int *)malloc((n * 4) * sizeof(int));	 // 4 values: offset, xpos, ypos, weight
	double *wt = (double *)malloc((n) * sizeof(double)); // weight: temporary
	int i = 0;
	double expd = 2.0 * sigmamm * sigmamm;
	for (int zi = zlo; zi < (zlo + z); zi++)
		for (int yi = ylo; yi < (ylo + y); yi++)
			for (int xi = xlo; xi < (xlo + x); xi++) {
				flt dx = (xi * nim->dx);
				flt dy = (yi * nim->dy);
				flt dz = (zi * nim->dz);
				flt dist = sqrt(dx * dx + dy * dy + dz * dz);
				// if (dist > mmCutoff) continue; //<- fsl fills all
				kernel[i] = xi + (yi * nim->nx) + (zi * nim->nx * nim->ny);
				kernel[i + n] = xi;		// left-right wrap detection
				kernel[i + n + n] = yi; // anterior-posterior wrap detection
				// kernel[i+n+n+n] = kernelWeight; //kernel height
				wt[i] = exp(-1.0 * (dist * dist) / expd);
				i++;
			}
#endif
	double sum = 0.0;
	for (int i = 0; i < n; i++)
		sum += wt[i];
	// sum of entire gaussian is 1
	double scale = 1.0 / sum;
	scale *= (double)INT_MAX; // we use integer scaling: in future faster to typecast integer as flt (if int=32bit) or double (if int=64bit)
	for (int i = 0; i < n; i++)
		kernel[i + n + n + n] = wt[i] * scale;
	free(wt);
	return kernel;
} // make_kernel_gauss()

#ifdef HAVE_TENSOR
staticx flt calmax(nifti_image *nim) {
	if ((nim->nvox < 1) || (nim->datatype != DT_CALC))
		return 0.0;
	flt *in32 = (flt *)nim->data;
	flt mx = in32[0];
	for (size_t i = 0; i < nim->nvox; i++)
		mx = MAX(mx, in32[i]);
	return mx;
} // calmax()

staticx flt calmin(nifti_image *nim) {
	if ((nim->nvox < 1) || (nim->datatype != DT_CALC))
		return 0.0;
	flt *in32 = (flt *)nim->data;
	flt mn = in32[0];
	for (size_t i = 0; i < nim->nvox; i++)
		mn = MIN(mn, in32[i]);
	return mn;
} // calmin()
#endif // HAVE_TENSOR

staticx int nifti_tensor_2(nifti_image *nim, int lower2upper) {
	int nvox3D = nim->nx * nim->ny * nim->nz;
	if ((nim->datatype != DT_CALC) || (nvox3D < 1))
		return 1;
	int nVol = (int)(nim->nvox / nvox3D);
	if (nVol != 6) {
		printfx("nifti_tensor_2: input must have precisely 6 volumes (not %d)\n", nVol);
		return 1;
	}
	// 3dAFNItoNIFTI does not set intent_code to NIFTI_INTENT_SYMMATRIX, so check dimensions
	if ((lower2upper) && (nim->nt == 6))
		printfx("nifti_tensor_2: check images (header suggests already in upper triangle format)\n");
	if ((!lower2upper) && (nim->nt == 6))
		printfx("nifti_tensor_2: check images (header suggests already in lower triangle format)\n");
	// lower xx xy yy xz yz zz
	// upper xx xy xz yy yz zz
	// swap volumes 3 and 4
	flt *in32 = (flt *)nim->data;
	flt *tmp = (flt *)malloc(nvox3D * sizeof(flt));
	if (!tmp)
		return 1;
	flt *v3 = in32 + (2 * nvox3D);
	flt *v4 = in32 + (3 * nvox3D);
	xmemcpy(tmp, v4, nvox3D * sizeof(flt));
	xmemcpy(v4, v3, nvox3D * sizeof(flt));
	xmemcpy(v3, tmp, nvox3D * sizeof(flt));
	free(tmp);
	if (lower2upper) {
		// FSL uses non-standard upper triangle
		// nim->dim[0] = 4;
		// for (int i = 4; i < 8; i++)
		//	nim->dim[i] = 1;
		// nim->dim[4] = 6;
		nim->ndim = 4;
		nim->nt = 6;
		nim->nu = 1;
		nim->nv = 1;
		nim->nw = 1;
	} else { // upper2lower
		// lower is NIfTI default, used by AFNI, Camino, ANTS
		nim->intent_code = NIFTI_INTENT_SYMMATRIX;
		/*! To store an NxN symmetric matrix at each voxel:
		- dataset must have a 5th dimension
		- intent_code must be NIFTI_INTENT_SYMMATRIX
		- dim[5] must be N*(N+1)/2
		- intent_p1 must be N (in float format)
		- the matrix values A[i][[j] are stored in row-order:
		- A[0][0]
		- A[1][0] A[1][1]
		- A[2][0] A[2][1] A[2][2]
		- etc.: row-by-row*/
		// nim->dim[0] = 5;
		// for (int i = 4; i < 8; i++)
		//	nim->dim[i] = 1;
		// nim->dim[5] = 6;
		nim->ndim = 5;
		nim->nt = 1;
		nim->nu = 6;
		nim->nv = 1;
		nim->nw = 1;
	}
	return 0;
} // nifti_tensor_2()

staticx int nifti_tensor_decomp(nifti_image *nim, int isUpperTriangle, gzModes gzMode) {
// MD= (Dxx+Dyy+Dzz)/3
// https://github.com/ANTsX/ANTs/wiki/Importing-diffusion-tensor-data-from-other-software
// dtifit produces upper-triangular order: xx xy xz yy yz zz
// MD = 1/3*(Dxx+Dyy+Dzz)
// FA= sqrt(3/2)*sqrt(((Dx-MD)^2+(Dy-MD)^2+(Dz-MD^2))/(Dx^2+Dy^2+Dz^2))
// fslmaths tensor.nii -tensor_decomp bork.nii
// 3dDTeig -uddata -sep_dsets -prefix AFNIdwi.nii tensor.nii
// 3dDTeig expects LOWER diagonal order unless -uddata
// Dxx,Dxy,Dyy,Dxz,Dyz,Dzz
// https://afni.nimh.nih.gov/pub/dist/doc/program_help/3dDTeig.html
// dxx, dxy, dyy, dxz, dyz, dzz
// 3dDTeig -uddata -prefix AFNIdwi.nii tensor.nii
// fslmaths tensor.nii -tensor_decomp bork.nii
// Creates 5*3D and 3*4D files for a total of 14 volumes L1,L2,L3,V1(3),V2(3),V3(3),FA,MD
#ifdef HAVE_TENSOR
	if ((nim->nvox < 1) || (nim->nx < 2) || (nim->ny < 2) || (nim->nz < 1))
		return 1;
	if (nim->datatype != DT_CALC)
		return 1;
	int nvox3D = nim->nx * nim->ny * nim->nz;
	int nVol = (int)(nim->nvox / nvox3D);
	if (nVol != 6) {
		printfx("nifti_tensor_decomp: input must have precisely 6 volumes (not %d)\n", nVol);
		return 1;
	}
	size_t nvox3DSize = (size_t)nvox3D;
	size_t out32Count, out32Bytes;
	if (nii_mul_size(14, nvox3DSize, &out32Count) ||
		nii_mul_size(out32Count, sizeof(flt), &out32Bytes))
		return 1;
	flt *in32 = (flt *)nim->data;
// detect if data is upper or lower triangle
//  The "YY" component should be brighter (strongly positive) than the off axis XZ
#define detectUpperOrLower
#ifdef detectUpperOrLower
	double sumV3 = 0.0;				// 3rd volume, YY for lower, XZ for upper
	double sumV4 = 0.0;				// 4th volume, XZ for lower, YY for upper
	flt *v32 = in32 + (nvox3D * 2); // offset to 3rd volume
	for (size_t i = 0; i < nvox3D; i++)
		sumV3 += v32[i];
	v32 = in32 + (nvox3D * 3); // offset to 4th volume
	for (size_t i = 0; i < nvox3D; i++)
		sumV4 += v32[i];
	if ((sumV4 > sumV3) && (!isUpperTriangle))
		printfx("nifti_tensor_decomp: check results, input looks like UPPER triangle.\n");
	if ((sumV4 < sumV3) && (isUpperTriangle))
		printfx("nifti_tensor_decomp: check results, input looks like LOWER triangle.\n");
#endif
	flt *out32 = (flt *)malloc(out32Bytes);
	void *dat = (void *)nii_calloc(nvox3DSize, sizeof(flt));
	if (out32 == NULL || dat == NULL) {
		free(out32);
		free(dat);
		printfx("nifti_tensor_decomp failed to allocate memory\n");
		return 1;
	}
	for (size_t i = 0; i < nvox3D; i++) {
		// n.b. in6 and out14 are ALWAYS float regardless of DT32, e.g. single even if DT=double
		float in6[6];
		float out14[14];
		size_t iv = i;
		for (int v = 0; v < 6; v++) {
			in6[v] = in32[iv];
			iv += nvox3D;
		}
		EIG_tsfunc(0, in6, out14, isUpperTriangle);
		size_t ov = i;
		for (int v = 0; v < 14; v++) {
			out32[ov] = out14[v];
			ov += nvox3D;
		}
	}
	free(nim->data);
	// Creates 5*3D and 3*4D files for a total of 14 volumes L1(0),L2(1),L3(2),V1(3,4,5),V2(6,7,8),V3(9,10,11),FA(12),MD(13)
	flt *outv;
	// save 4D images
	nim->cal_min = -1;
	nim->cal_max = 1;
	nim->nvox = nvox3D * 3;
	nim->ndim = 4;
	nim->nt = 3;
	nim->nu = 1;
	nim->nv = 1;
	nim->nw = 1;
	// nim->dim[0] = 4;
	// nim->dim[4] = 3;
	// for (int i = 5; i < 8; i++)
	//	nim->dim[i] = 1;
	// void * dat = (void *)calloc(1, 3*nvox3D * sizeof(flt)) ;
	// nim->data = dat;
	// flt * fa32 = (flt *) dat;
	// save V1
	int save_rc = 0;   /* OR of every write status: a single failed output fails the op */
	outv = out32 + (nvox3D * 3);
	nim->data = (void *)outv;
	save_rc |= nifti_save(nim, "_V1", gzMode);
	// save V2
	outv = out32 + (nvox3D * 6);
	// xmemcpy(fa32, outv, 3*nvox3D*sizeof(flt));
	nim->data = (void *)outv;
	save_rc |= nifti_save(nim, "_V2", gzMode);
	// save V3
	outv = out32 + (nvox3D * 9);
	// xmemcpy(fa32, outv, 3*nvox3D*sizeof(flt));
	nim->data = (void *)outv;
	save_rc |= nifti_save(nim, "_V3", gzMode);
	// release 4D memory
	// free(dat);
	// save 3D images
	nim->cal_min = 0;
	nim->cal_max = 0;
	nim->nvox = nvox3D * 1;
	nim->ndim = 3;
	nim->nt = 1;
	// nim->dim[0] = 3;
	// nim->dim[4] = 1;
	// save L1
	outv = out32;
	// xmemcpy(fa32, outv, nvox3D*sizeof(flt));
	nim->data = (void *)outv;
	nim->cal_max = calmax(nim);
	save_rc |= nifti_save(nim, "_L1", gzMode);
	// save L2
	outv = out32 + (nvox3D * 1);
	// xmemcpy(fa32, outv, nvox3D*sizeof(flt));
	nim->data = (void *)outv;
	nim->cal_max = calmax(nim);
	save_rc |= nifti_save(nim, "_L2", gzMode);
	// save L3
	outv = out32 + (nvox3D * 2);
	// xmemcpy(fa32, outv, nvox3D*sizeof(flt));
	nim->data = (void *)outv;
	nim->cal_max = calmax(nim);
	save_rc |= nifti_save(nim, "_L3", gzMode);
	// save MD
	outv = out32 + (nvox3D * 13);
	// xmemcpy(fa32, outv, nvox3D*sizeof(flt));
	nim->data = (void *)outv;
	nim->cal_min = calmin(nim);
	nim->cal_max = calmax(nim);
	save_rc |= nifti_save(nim, "_MD", gzMode);
	// single volume data
	nim->data = dat;
	flt *fa32 = (flt *)dat;
	// save MO
	// MODE https://www.jiscmail.ac.uk/cgi-bin/webadmin?A2=FSL;4fbed3d1.1103
	//  compute MO (MODE) from L1, L2, L3, MD
	// e1=l1-MD, e2=l2-MD, e3=l3-MD;
	// n = (e1 + e2 - 2*e3)*(2*e1 - e2 - e3)*(e1 - 2*e2 + e3);
	// d = (e1*e1 + e2*e2 + e3*e3 - e1*e2 - e2*e3 - e1*e3);
	// d = 2*d*d*d;
	// mode = n/d;
	// something is wrong with this formula.
	//  a. Ennis 2006 includes a sqrt that can not be factored out
	//  b. results differ from fslmaths
	nim->cal_min = -1;
	nim->cal_max = 1;
	flt *L1 = out32;
	flt *L2 = out32 + (nvox3D * 1);
	flt *L3 = out32 + (nvox3D * 2);
	flt *MD = out32 + (nvox3D * 13);
	for (size_t i = 0; i < nvox3D; i++) {
		flt e1 = L1[i] - MD[i];
		flt e2 = L2[i] - MD[i];
		flt e3 = L3[i] - MD[i];
		flt n = (e1 + e2 - 2 * e3) * (2 * e1 - e2 - e3) * (e1 - 2 * e2 + e3);
		flt d = (e1 * e1 + e2 * e2 + e3 * e3 - e1 * e2 - e2 * e3 - e1 * e3);
		d = sqrt(d); // Correlation r = 0.999746
		d = 2 * d * d * d;
		// d = sqrt(d); //Correlation r = 0.990319
		if (d != 0)
			d = n / d; // mode
		d = MIN(d, 1.0);
		d = MAX(d, -1.0);
		fa32[i] = d;
	}
	save_rc |= nifti_save(nim, "_MO", gzMode);
	// save FA
	outv = out32 + (nvox3D * 12);
	xmemcpy(fa32, outv, nvox3D * sizeof(flt));
	nim->cal_min = 0;
	nim->cal_max = 1;
	save_rc |= nifti_save(nim, "_FA", gzMode);
	// keep FA in memory
	nim->cal_max = 0;
	free(out32);
	if (save_rc)
		printfx("tensor decomposition: one or more output volumes failed to write\n");
	return save_rc ? 1 : 0;
#else
	(void)nim;
	(void)isUpperTriangle;
	(void)gzMode;
	printfx("not compiled to support tensor_decomp\n");
	return 1;
#endif
} // nifti_tensor_decomp()

staticx void kernel3D_dilall(nifti_image *nim, int *kernel, int nkernel, int vol) {
	int nVox3D = nim->nx * nim->ny * nim->nz;
	flt *f32 = (flt *)nim->data;
	f32 += (nVox3D * vol);
	flt *inf32 = (flt *)malloc(nVox3D * sizeof(flt));
	xmemcpy(inf32, f32, nVox3D * sizeof(flt)); // memcpy(dest, src, sz)
	int nxy = nim->nx * nim->ny;
	size_t nZero = 1, nFilled = 1;
	// stop when a pass fills nothing: zeros enclosed by NaN/Inf, an all-zero volume, or a neighbour mean of exactly 0
	while (nZero > 0 && nFilled > 0) {
		nZero = 0;
		nFilled = 0;
		for (int z = 0; z < nim->nz; z++) {
			int i = (z * nxy) - 1; // offset
			for (int y = 0; y < nim->ny; y++) {
				for (int x = 0; x < nim->nx; x++) {
					i++;
					if (inf32[i] != 0.0)
						continue;
					int nNot0 = 0;
					flt sum = 0.0f;
					for (size_t k = 0; k < nkernel; k++) {
						int64_t vx = i + kernel[k];
						if ((vx < 0) || (vx >= nVox3D) || (inf32[vx] == 0.0) || (!isfinite(inf32[vx]))) // skip zero + NaN/inf (was `== NAN`, always false)
							continue;
						// next handle edge cases
						int dx = x + kernel[k + nkernel];
						if ((dx < 0) || (dx >= nim->nx))
							continue; // wrapped left-right
						int dy = y + kernel[k + nkernel + nkernel];
						if ((dy < 0) || (dy >= nim->ny))
							continue; // wrapped anterior-posterior
						nNot0++;
						sum += inf32[vx];
					} // for k
					if (nNot0 > 0)
						f32[i] = sum / nNot0;
					if (f32[i] != 0.0)
						nFilled++;
					nZero++;
				} // for x
			} // for y
		} // for z
		xmemcpy(inf32, f32, nVox3D * sizeof(flt));
		// printf("n=0: %zu\n", nZero);
	} // nZero > 0
	free(inf32);
} // kernel3D_dilall()

typedef struct {
	int xlo, xhi;
	int ylo, yhi;
	int zlo, zhi;
} kernel_extents3d;

/* Recover the relative-coordinate bounds already encoded in the four parallel kernel arrays.
   Every in-tree kernel builder satisfies offset = dx + dy*nx + dz*nx*ny. If a future/custom
   builder does not, the mean path simply retains the fully checked scalar loop everywhere. */
staticx int kernel_get_extents3d(const int *kernel, int nkernel, int nx, int nxy,
								  kernel_extents3d *e) {
	if (!kernel || nkernel < 1 || nx < 1 || nxy < 1 || !e)
		return 1;
	e->xlo = e->xhi = kernel[nkernel];
	e->ylo = e->yhi = kernel[nkernel + nkernel];
	int64_t rem0 = (int64_t)kernel[0] - e->xlo - (int64_t)e->ylo * nx;
	if ((rem0 % nxy) != 0)
		return 1;
	int64_t dz0 = rem0 / nxy;
	if (dz0 < INT_MIN || dz0 > INT_MAX)
		return 1;
	e->zlo = e->zhi = (int)dz0;
	for (int k = 1; k < nkernel; k++) {
		int dx = kernel[k + nkernel];
		int dy = kernel[k + nkernel + nkernel];
		int64_t rem = (int64_t)kernel[k] - dx - (int64_t)dy * nx;
		if ((rem % nxy) != 0)
			return 1;
		int64_t dz = rem / nxy;
		if (dz < INT_MIN || dz > INT_MAX)
			return 1;
		e->xlo = MIN(e->xlo, dx);
		e->xhi = MAX(e->xhi, dx);
		e->ylo = MIN(e->ylo, dy);
		e->yhi = MAX(e->yhi, dy);
		e->zlo = MIN(e->zlo, (int)dz);
		e->zhi = MAX(e->zhi, (int)dz);
	}
	return 0;
}

/* Checked border voxel. Kernel order and arithmetic match the historical gather exactly. */
static inline flt kernel_mean_border(const flt *inf32, int i, int x, int y,
								 int nx, int ny, int nVox3D, const int *kernel,
								 const flt *kwt, int nkernel, int normalized) {
	flt sum = 0.0;
	flt wt = 0.0;
	for (int k = 0; k < nkernel; k++) {
		int64_t vx = (int64_t)i + kernel[k];
		if (vx < 0 || vx >= nVox3D)
			continue;
		int dx = x + kernel[k + nkernel];
		if (dx < 0 || dx >= nx)
			continue;
		int dy = y + kernel[k + nkernel + nkernel];
		if (dy < 0 || dy >= ny)
			continue;
		sum += inf32[vx] * kwt[k];
		if (normalized)
			wt += kwt[k];
	}
	return normalized ? sum / wt : sum;
}

/* Weighted mean with a branch-free interior. Eight adjacent outputs share each kernel lookup and
   expose contiguous loads to SLP/NEON/SIMD128, while every output retains the original kernel-tap
   accumulation order. Borders use the checked local gather above. This remains O(k^3), so a NaN
   or infinity can affect only voxels whose actual kernel contains it; unlike the archived running
   sums in noncompliant.md, no non-finite value is added and later subtracted from shared state. */
staticx int kernel3D_mean(flt *f32, const flt *inf32, int nx, int ny, int nz,
						  const int *kernel, int nkernel, int normalized) {
	size_t kwtBytes;
	if (nii_mul_size((size_t)nkernel, sizeof(flt), &kwtBytes))
		return 1;
	flt *kwt = (flt *)malloc(kwtBytes);
	if (!kwt)
		return 1;
	for (int k = 0; k < nkernel; k++)
		kwt[k] = (flt)((double)kernel[k + nkernel + nkernel + nkernel] / (double)INT_MAX);

	int nxy = nx * ny;
	int nVox3D = nxy * nz;
	kernel_extents3d e;
	int have_extents = kernel_get_extents3d(kernel, nkernel, nx, nxy, &e) == 0;
	for (int z = 0; z < nz; z++) {
		for (int y = 0; y < ny; y++) {
			int row = z * nxy + y * nx;
			int yz_interior = have_extents &&
				((int64_t)y + e.ylo >= 0) && ((int64_t)y + e.yhi < ny) &&
				((int64_t)z + e.zlo >= 0) && ((int64_t)z + e.zhi < nz);
			if (!yz_interior) {
				for (int x = 0; x < nx; x++)
					f32[row + x] = kernel_mean_border(inf32, row + x, x, y, nx, ny,
													 nVox3D, kernel, kwt, nkernel, normalized);
				continue;
			}

			int xlo = (int)MIN((int64_t)nx, MAX((int64_t)0, -(int64_t)e.xlo));
			int xhi = (int)MIN((int64_t)nx, MAX((int64_t)0, (int64_t)nx - e.xhi));
			int x = 0;
			for (; x < xlo; x++)
				f32[row + x] = kernel_mean_border(inf32, row + x, x, y, nx, ny,
												 nVox3D, kernel, kwt, nkernel, normalized);

			for (; (xhi - x) >= 8; x += 8) {
				flt sum0 = 0.0, sum1 = 0.0, sum2 = 0.0, sum3 = 0.0;
				flt sum4 = 0.0, sum5 = 0.0, sum6 = 0.0, sum7 = 0.0;
				flt wt = 0.0;
				int i = row + x;
				for (int k = 0; k < nkernel; k++) {
					const flt *p = inf32 + i + kernel[k];
					flt w = kwt[k];
					sum0 += p[0] * w;
					sum1 += p[1] * w;
					sum2 += p[2] * w;
					sum3 += p[3] * w;
					sum4 += p[4] * w;
					sum5 += p[5] * w;
					sum6 += p[6] * w;
					sum7 += p[7] * w;
					if (normalized)
						wt += w;
				}
				if (normalized) {
					f32[i] = sum0 / wt; f32[i + 1] = sum1 / wt;
					f32[i + 2] = sum2 / wt; f32[i + 3] = sum3 / wt;
					f32[i + 4] = sum4 / wt; f32[i + 5] = sum5 / wt;
					f32[i + 6] = sum6 / wt; f32[i + 7] = sum7 / wt;
				} else {
					f32[i] = sum0; f32[i + 1] = sum1; f32[i + 2] = sum2; f32[i + 3] = sum3;
					f32[i + 4] = sum4; f32[i + 5] = sum5; f32[i + 6] = sum6; f32[i + 7] = sum7;
				}
			}
			for (; x < xhi; x++) {
				flt sum = 0.0;
				flt wt = 0.0;
				int i = row + x;
				for (int k = 0; k < nkernel; k++) {
					sum += inf32[i + kernel[k]] * kwt[k];
					if (normalized)
						wt += kwt[k];
				}
				f32[i] = normalized ? sum / wt : sum;
			}
			for (; x < nx; x++)
				f32[row + x] = kernel_mean_border(inf32, row + x, x, y, nx, ny,
												 nVox3D, kernel, kwt, nkernel, normalized);
		}
	}
	free(kwt);
	return 0;
}

static inline flt kernel_extreme_border(const flt *inf32, int i, int x, int y,
									int nx, int ny, int nVox3D, const int *kernel,
									int nkernel, int isMax) {
	flt value = inf32[i];
	for (int k = 0; k < nkernel; k++) {
		int64_t vx = (int64_t)i + kernel[k];
		if (vx < 0 || vx >= nVox3D)
			continue;
		int dx = x + kernel[k + nkernel];
		if (dx < 0 || dx >= nx)
			continue;
		int dy = y + kernel[k + nkernel + nkernel];
		if (dy < 0 || dy >= ny)
			continue;
		flt sample = inf32[vx];
		if (isMax) {
			/* Preserve the historical unordered comparison: a NaN sample replaces the current
			   value, then the next ordered sample can replace that NaN. Kernel order matters. */
			if (!(sample <= value))
				value = sample;
		} else if (value > sample) {
			/* MIN(value, sample): a NaN sample is ignored; a NaN center remains NaN. */
			value = sample;
		}
	}
	return value;
}

/* Maximum/minimum filters with the same independent-output SLP strategy as kernel3D_mean.
   Comparisons intentionally mirror the old scalar source instead of using fmin/fmax, whose NaN
   selection rules differ from the long-standing niimath/FSL-compatible neighborhood behavior. */
staticx void kernel3D_extreme(flt *f32, const flt *inf32, int nx, int ny, int nz,
							 const int *kernel, int nkernel, int isMax) {
	int nxy = nx * ny;
	int nVox3D = nxy * nz;
	kernel_extents3d e;
	int have_extents = kernel_get_extents3d(kernel, nkernel, nx, nxy, &e) == 0;
	for (int z = 0; z < nz; z++) {
		for (int y = 0; y < ny; y++) {
			int row = z * nxy + y * nx;
			int yz_interior = have_extents &&
				((int64_t)y + e.ylo >= 0) && ((int64_t)y + e.yhi < ny) &&
				((int64_t)z + e.zlo >= 0) && ((int64_t)z + e.zhi < nz);
			if (!yz_interior) {
				for (int x = 0; x < nx; x++)
					f32[row + x] = kernel_extreme_border(inf32, row + x, x, y, nx, ny,
														nVox3D, kernel, nkernel, isMax);
				continue;
			}
			int xlo = (int)MIN((int64_t)nx, MAX((int64_t)0, -(int64_t)e.xlo));
			int xhi = (int)MIN((int64_t)nx, MAX((int64_t)0, (int64_t)nx - e.xhi));
			int x = 0;
			for (; x < xlo; x++)
				f32[row + x] = kernel_extreme_border(inf32, row + x, x, y, nx, ny,
													 nVox3D, kernel, nkernel, isMax);
			for (; (xhi - x) >= 8; x += 8) {
				int i = row + x;
				flt v0 = inf32[i], v1 = inf32[i + 1], v2 = inf32[i + 2], v3 = inf32[i + 3];
				flt v4 = inf32[i + 4], v5 = inf32[i + 5], v6 = inf32[i + 6], v7 = inf32[i + 7];
				for (int k = 0; k < nkernel; k++) {
					const flt *p = inf32 + i + kernel[k];
					if (isMax) {
						if (!(p[0] <= v0)) v0 = p[0]; if (!(p[1] <= v1)) v1 = p[1];
						if (!(p[2] <= v2)) v2 = p[2]; if (!(p[3] <= v3)) v3 = p[3];
						if (!(p[4] <= v4)) v4 = p[4]; if (!(p[5] <= v5)) v5 = p[5];
						if (!(p[6] <= v6)) v6 = p[6]; if (!(p[7] <= v7)) v7 = p[7];
					} else {
						if (v0 > p[0]) v0 = p[0]; if (v1 > p[1]) v1 = p[1];
						if (v2 > p[2]) v2 = p[2]; if (v3 > p[3]) v3 = p[3];
						if (v4 > p[4]) v4 = p[4]; if (v5 > p[5]) v5 = p[5];
						if (v6 > p[6]) v6 = p[6]; if (v7 > p[7]) v7 = p[7];
					}
				}
				f32[i] = v0; f32[i + 1] = v1; f32[i + 2] = v2; f32[i + 3] = v3;
				f32[i + 4] = v4; f32[i + 5] = v5; f32[i + 6] = v6; f32[i + 7] = v7;
			}
			for (; x < xhi; x++) {
				int i = row + x;
				flt value = inf32[i];
				for (int k = 0; k < nkernel; k++) {
					flt sample = inf32[i + kernel[k]];
					if (isMax) {
						if (!(sample <= value)) value = sample;
					} else if (value > sample) value = sample;
				}
				f32[i] = value;
			}
			for (; x < nx; x++)
				f32[row + x] = kernel_extreme_border(inf32, row + x, x, y, nx, ny,
													 nVox3D, kernel, nkernel, isMax);
		}
	}
}

static inline flt kernel_ero_border(const flt *inf32, nvox_t i, int x, int y,
								int nx, int ny, nvox_t nVox3D, const int *kernel, int nkernel) {
	if (inf32[i] == 0.0)
		return 0.0;
	for (int k = 0; k < nkernel; k++) {
		int64_t vx = (int64_t)i + kernel[k];
		if (vx < 0 || vx >= nVox3D || inf32[vx] != 0.0)
			continue;
		int dx = x + kernel[k + nkernel];
		if (dx < 0 || dx >= nx)
			continue;
		int dy = y + kernel[k + nkernel + nkernel];
		if (dy >= 0 && dy < ny)
			return 0.0;
	}
	return inf32[i];
}

/* Binary erosion: each lane independently records whether its center or any valid kernel sample
   is exactly zero. NaN and infinities remain non-zero, matching the historical gather and FSL. */
staticx void kernel3D_ero(flt *f32, const flt *inf32, int nx, int ny, int nz,
						 const int *kernel, int nkernel) {
	nvox_t nxy = (nvox_t)nx * ny;
	nvox_t nVox3D = nxy * nz;
	kernel_extents3d e;
	int have_extents = nxy <= INT_MAX &&
		kernel_get_extents3d(kernel, nkernel, nx, (int)nxy, &e) == 0;
	for (int z = 0; z < nz; z++) {
		for (int y = 0; y < ny; y++) {
			nvox_t row = (nvox_t)z * nxy + (nvox_t)y * nx;
			int yz_interior = have_extents &&
				((int64_t)y + e.ylo >= 0) && ((int64_t)y + e.yhi < ny) &&
				((int64_t)z + e.zlo >= 0) && ((int64_t)z + e.zhi < nz);
			if (!yz_interior) {
				for (int x = 0; x < nx; x++)
					f32[row + x] = kernel_ero_border(inf32, row + x, x, y, nx, ny,
												 nVox3D, kernel, nkernel);
				continue;
			}
			int xlo = (int)MIN((int64_t)nx, MAX((int64_t)0, -(int64_t)e.xlo));
			int xhi = (int)MIN((int64_t)nx, MAX((int64_t)0, (int64_t)nx - e.xhi));
			int x = 0;
			for (; x < xlo; x++)
				f32[row + x] = kernel_ero_border(inf32, row + x, x, y, nx, ny,
											 nVox3D, kernel, nkernel);
			for (; (xhi - x) >= 8; x += 8) {
				nvox_t i = row + x;
				int keep0 = inf32[i] != 0.0, keep1 = inf32[i + 1] != 0.0;
				int keep2 = inf32[i + 2] != 0.0, keep3 = inf32[i + 3] != 0.0;
				int keep4 = inf32[i + 4] != 0.0, keep5 = inf32[i + 5] != 0.0;
				int keep6 = inf32[i + 6] != 0.0, keep7 = inf32[i + 7] != 0.0;
				for (int k = 0; k < nkernel; k++) {
					const flt *p = inf32 + i + kernel[k];
					keep0 &= p[0] != 0.0; keep1 &= p[1] != 0.0;
					keep2 &= p[2] != 0.0; keep3 &= p[3] != 0.0;
					keep4 &= p[4] != 0.0; keep5 &= p[5] != 0.0;
					keep6 &= p[6] != 0.0; keep7 &= p[7] != 0.0;
				}
				f32[i] = keep0 ? inf32[i] : 0.0; f32[i + 1] = keep1 ? inf32[i + 1] : 0.0;
				f32[i + 2] = keep2 ? inf32[i + 2] : 0.0; f32[i + 3] = keep3 ? inf32[i + 3] : 0.0;
				f32[i + 4] = keep4 ? inf32[i + 4] : 0.0; f32[i + 5] = keep5 ? inf32[i + 5] : 0.0;
				f32[i + 6] = keep6 ? inf32[i + 6] : 0.0; f32[i + 7] = keep7 ? inf32[i + 7] : 0.0;
			}
			for (; x < xhi; x++) {
				nvox_t i = row + x;
				int keep = inf32[i] != 0.0;
				for (int k = 0; k < nkernel; k++)
					keep &= inf32[i + kernel[k]] != 0.0;
				f32[i] = keep ? inf32[i] : 0.0;
			}
			for (; x < nx; x++)
				f32[row + x] = kernel_ero_border(inf32, row + x, x, y, nx, ny,
											 nVox3D, kernel, nkernel);
		}
	}
}

staticx int kernel3D(nifti_image *nim, enum eOp op, int *kernel, int nkernel, nvox_t vol) {
	nvox_t nVox3DWide;
	if (nii_nvox3d(nim, &nVox3DWide))
		return 1;
	if (op != erok && (nVox3DWide > INT_MAX || vol > INT_MAX))
		return 1;
	flt *f32 = (flt *)nim->data;
	f32 += nVox3DWide * vol;
	size_t bytes;
	if (nii_mul_size((size_t)nVox3DWide, sizeof(flt), &bytes))
		return 1;
	flt *inf32 = (flt *)malloc(bytes);
	if (!inf32) { printfx("** kernel3D: out of memory\n"); return 1; }
	xmemcpy(inf32, f32, bytes);
	if (op == erok) {
		kernel3D_ero(f32, inf32, nim->nx, nim->ny, nim->nz, kernel, nkernel);
		free(inf32);
		return 0;
	}
	int nVox3D = (int)nVox3DWide;
	int nxy = nim->nx * nim->ny;
	if (op == fmediank) {
		flt *vxls = (flt *)malloc((nkernel) * sizeof(flt));
		if (!vxls) { free(inf32); printfx("** kernel3D: out of memory\n"); return 1; }
		for (int z = 0; z < nim->nz; z++) {
			int i = (z * nxy) - 1; // offset
			for (int y = 0; y < nim->ny; y++) {
				for (int x = 0; x < nim->nx; x++) {
					i++;
					// if (inf32[i] != 0.0)
					//	continue;
					int nOK = 0;
					for (size_t k = 0; k < nkernel; k++) {
						int64_t vx = i + kernel[k];
						if ((vx < 0) || (vx >= nVox3D))
							continue;
						// next handle edge cases
						int dx = x + kernel[k + nkernel];
						if ((dx < 0) || (dx >= nim->nx))
							continue; // wrapped left-right
						int dy = y + kernel[k + nkernel + nkernel];
						if ((dy < 0) || (dy >= nim->ny))
							continue; // wrapped anterior-posterior
						if (!isfinite(inf32[vx])) // skip NaN/inf (was `== NAN`, always false)
							continue;
						vxls[nOK] = inf32[vx];
						nOK++;
					} // for k
					if (nOK < 1)
						continue;
					int itm = (nOK * 0.5);
					f32[i] = select_kth_flt(vxls, nOK, itm); // median, was qsort+index
				} // for x
			} // for y
		} // for z
		free(vxls);
	} else if (op == dilDk) { // Modal Dilation of non-zero voxels
		// for ties, choose larger value
		flt *vxls = (flt *)malloc((nkernel) * sizeof(flt));
		if (!vxls) { free(inf32); printfx("** kernel3D: out of memory\n"); return 1; }
		for (int z = 0; z < nim->nz; z++) {
			int i = (z * nxy) - 1; // offset
			for (int y = 0; y < nim->ny; y++) {
				for (int x = 0; x < nim->nx; x++) {
					i++;
					if (inf32[i] != 0.0)
						continue;
					int nOK = 0;
					for (size_t k = 0; k < nkernel; k++) {
						int64_t vx = i + kernel[k];
						if ((vx < 0) || (vx >= nVox3D))
							continue;
						// next handle edge cases
						int dx = x + kernel[k + nkernel];
						if ((dx < 0) || (dx >= nim->nx))
							continue; // wrapped left-right
						int dy = y + kernel[k + nkernel + nkernel];
						if ((dy < 0) || (dy >= nim->ny))
							continue; // wrapped anterior-posterior
						if ((inf32[vx] == 0.0) || (!isfinite(inf32[vx]))) // skip zero + NaN/inf (was `== NAN`, always false)
							continue;
						vxls[nOK] = inf32[vx];
						nOK++;
					} // for k
					if (nOK < 1)
						continue;
					isort_flt(vxls, nOK); // modal dilation needs full order (small kernel); was qsort
					float value = vxls[nOK - 1];
					float mode = value;
					int count = 1;
					int countMode = 1;
					if (nOK > 1) {
						for (int k = (nOK - 2); k >= 0; k--) {
							if (vxls[k] == value) { // count occurrences of the current number
								count++;
								if (count > countMode) {
									countMode = count; // mode is the most frequents occurrence
									mode = value;
								}
							} else { // now this is a different number
								value = vxls[k];
								count = 1; // reset count for the new number
							}
						}
					}
					f32[i] = mode;
				} // for x
			} // for y
		} // for z
		free(vxls);
	} else if (op == dilMk) { // Mean Dilation of non-zero voxels
		for (int z = 0; z < nim->nz; z++) {
			int i = (z * nxy) - 1; // offset
			for (int y = 0; y < nim->ny; y++) {
				for (int x = 0; x < nim->nx; x++) {
					i++;
					if (inf32[i] != 0.0)
						continue;
					int nNot0 = 0;
					flt sum = 0.0f;
					for (size_t k = 0; k < nkernel; k++) {
						int64_t vx = i + kernel[k];
						if ((vx < 0) || (vx >= nVox3D) || (inf32[vx] == 0.0) || (!isfinite(inf32[vx]))) // skip zero + NaN/inf (was `== NAN`, always false)
							continue;
						// next handle edge cases
						int dx = x + kernel[k + nkernel];
						if ((dx < 0) || (dx >= nim->nx))
							continue; // wrapped left-right
						int dy = y + kernel[k + nkernel + nkernel];
						if ((dy < 0) || (dy >= nim->ny))
							continue; // wrapped anterior-posterior
						nNot0++;
						sum += inf32[vx];
					} // for k
					if (nNot0 > 0)
						f32[i] = sum / nNot0;
				} // for x
			} // for y
		} // for z
	} else if (op == dilFk) { // Maximum filtering of all voxels
		kernel3D_extreme(f32, inf32, nim->nx, nim->ny, nim->nz, kernel, nkernel, 1);
	} else if (op == dilallk) { //	-dilall : Apply -dilM repeatedly until the entire FOV is covered");
		kernel3D_dilall(nim, kernel, nkernel, vol);
	} else if (op == eroFk) { // Minimum filtering of all voxels
		kernel3D_extreme(f32, inf32, nim->nx, nim->ny, nim->nz, kernel, nkernel, 0);
	} else if (op == fmeank) { // Mean filtering, kernel weighted (conventionally used with gauss kernel) //u22a
		if (kernel3D_mean(f32, inf32, nim->nx, nim->ny, nim->nz, kernel, nkernel, 1)) {
			free(inf32);
			return 1;
		}
	} else if (op == fmeanzerok) { // Mean filtering, kernel weighted (negative and positive samples sume to zero: laplacian kernel) //u22a
		flt *kwt = (flt *)malloc(nkernel * sizeof(flt));
		if (!kwt) { free(inf32); printfx("** kernel3D: out of memory\n"); return 1; }
		for (int k = 0; k < nkernel; k++)
			kwt[k] = ((double)kernel[k + nkernel + nkernel + nkernel] / (double)INT_MAX);
		for (int z = 0; z < nim->nz; z++) {
			int i = (z * nxy) - 1; // offset
			for (int y = 0; y < nim->ny; y++) {
				for (int x = 0; x < nim->nx; x++) {
					i++;
					flt sumPos = 0.0f;
					flt wtPos = 0.0f;
					flt sumNeg = 0.0f;
					flt wtNeg = 0.0f;
					for (int k = 0; k < nkernel; k++) {
						int64_t vx = i + kernel[k];
						if ((vx < 0) || (vx >= nVox3D) || (!isfinite(inf32[vx]))) // skip NaN/inf (was `== NAN`, always false)
							continue;
						// next handle edge cases
						int dx = x + kernel[k + nkernel];
						if ((dx < 0) || (dx >= nim->nx))
							continue; // wrapped left-right
						int dy = y + kernel[k + nkernel + nkernel];
						if ((dy < 0) || (dy >= nim->ny))
							continue; // wrapped anterior-posterior
						if (kwt[k] > 0.0) {
							sumPos += (inf32[vx] * kwt[k]);
							wtPos += kwt[k];
						} else {
							sumNeg += (inf32[vx] * kwt[k]);
							wtNeg += -kwt[k];
						}
					} // for k
					flt val = 0.0;
					if (wtPos > 0.0)
						val += sumPos / wtPos;
					if (wtNeg > 0.0)
						val += sumNeg / wtNeg;
					f32[i] = val;
				} // for x
			} // for y
		} // for z
		free(kwt);
	} else if (op == fmeanuk) { // Mean filtering, kernel weighted, un-normalized (gives edge effects)
		if (kernel3D_mean(f32, inf32, nim->nx, nim->ny, nim->nz, kernel, nkernel, 0)) {
			free(inf32);
			return 1;
		}
	} else {
		printfx("kernel3D: Unsupported operation\n");
		free(inf32);
		return 1;
	}
	free(inf32);
	return 0;
} // kernel3D

staticx int nifti_kernel(nifti_image *nim, enum eOp op, int *kernel, int nkernel) {
	if ((nim->nvox < 1) || (nim->nx < 2) || (nim->ny < 2) || (nim->nz < 1))
		return 1;
	if (nim->datatype != DT_CALC)
		return 1;
	nvox_t nVox3D;
	if (nii_nvox3d(nim, &nVox3D))
		return 1;
	nvox_t nVol = (nvox_t)(nim->nvox / (size_t)nVox3D);
	if (nVol < 1)
		return 1;
	if ((nkernel < 1) || (kernel == NULL))
		return 1;
	for (nvox_t v = 0; v < nVol; v++) {
		int ok = kernel3D(nim, op, kernel, nkernel, v);
		if (ok != 0)
			return ok;
	}
	return 0;
} // nifti_kernel()

staticx int nifti_zero_crossing(nifti_image *nim, int orient) {
	// https://homepages.inf.ed.ac.uk/rbf/HIPR2/zeros.htm
	//  implements: A better technique is to consider points on both sides of the threshold boundary, and choose the one with the lowest absolute magnitude of the Laplacian, which will hopefully be closest to the zero crossing.
	// we will define edges as voxels with zero crossings
	//  orient refers to slice direction: 1=x=Sagittal, 2=y=Coronal, 3=z=Axial, else 3D
	int nvox3D = nim->nx * nim->ny * MAX(nim->nz, 1);
	int nVol = nim->nvox / nvox3D;
	flt *inimg4D = (flt *)nim->data;
	int failed = 0;
#pragma omp parallel for reduction(|:failed)
	for (int v = 0; v < nVol; v++) {
		flt *inimg = inimg4D + (v * nvox3D);
		int nx = nim->nx;
		int ny = nim->ny;
		int nz = nim->nz;
		flt *img = padImg3D(inimg, &nx, &ny, &nz);
		if (!img) {
			failed = 1;
			continue;
		}
		int xi = 1;
		int yj = nx;
		int zk = nx * ny;
		// orient: only look for edges in 2D, ignore on dimension
		if (orient == 1)
			xi = yj;
		if (orient == 2)
			yj = 1;
		if (orient == 3)
			zk = 1;
		int nxy = nx * ny;
		// The padded-grid interior maps one-to-one onto the output. All neighbor offsets are
		// in bounds, so write each 0/1 result directly instead of pre-zeroing the full volume.
		for (int z = 1; z < (nz - 1); z++)
			for (int y = 1; y < (ny - 1); y++)
				for (size_t x = 1; x < (nx - 1); x++) {
					int64_t i = x + (y * nx) + (z * nxy);
					flt val = img[i];
					flt ival = -val;
					flt edge = 0.0;
					// logic: opposite polarities cause negative sign: pos*neg = neg; pos*pos=pos; neg*neg=pos
					// check six neighbors that share a face
					if (val > 0.0)
						edge = (img[i - xi] <= ival) || (img[i + xi] <= ival) || (img[i - yj] <= ival) || (img[i + yj] <= ival) || (img[i - zk] <= ival) || (img[i + zk] <= ival);
					else if (val < 0.0)
						edge = (img[i - xi] > ival) || (img[i + xi] > ival) || (img[i - yj] > ival) || (img[i + yj] > ival) || (img[i - zk] > ival) || (img[i + zk] > ival);
					*inimg++ = edge;
				}
		free(img);
	}
	if (failed)
		return 1;
	nim->scl_inter = 0.0;
	nim->scl_slope = 1.0;
	nim->cal_min = 0.0;
	nim->cal_max = 1.0;
	return 0;
} // nifti_zero_crossing()

#ifdef USING_TIMERS
double clockMsec() { // return milliseconds since midnight
	struct timespec _t;
	clock_gettime(CLOCK_MONOTONIC, &_t);
	return _t.tv_sec * 1000.0 + (_t.tv_nsec / 1.0e6);
}

long timediff(double startTimeMsec, double endTimeMsec) {
	return round(endTimeMsec - startTimeMsec);
}
#endif

staticx int nifti_dog(nifti_image *nim, flt SigmammPos, flt SigmammNeg, int orient) {
	// Difference of Gaussians (DoG): difference ratio of 1.6 approximates a Laplacian of Gaussian
	//  https://homepages.inf.ed.ac.uk/rbf/HIPR2/log.htm
	flt kKernelWid = 2.5; // ceil(2.5)
	int nvox3D;
	if (nii_nvox3d_int(nim, &nvox3D) || (nvox3D < 3) ||
		(nim->nvox % nvox3D) || (nim->datatype != DT_CALC)) {
		printfx("Image dimensions too small for Difference of Gaussian.\n");
		return 1;
	}
	if (SigmammPos == SigmammNeg) {
		printfx("Difference of Gaussian requires two different sigma values.\n");
		return 1;
	}
	if ((SigmammPos < 0) || (SigmammNeg < 0)) {
		printfx("Difference of Gaussian requires positive values of sigma.\n");
		return 1;
	}
#ifdef USING_TIMERS
	double startTime = clockMsec();
#endif
	flt sigmaMn = MIN(SigmammNeg, SigmammPos);
	flt sigmaMx = MAX(SigmammNeg, SigmammPos);
	// Optimization: use results from narrow blur (sigmaMn) as inputs for wide blur (sigmaMx)
	// consider desired blurs of 2mm and 3.2mm, we can instead compute 2mm and 2.5mmm
	// only about 10% faster for difference ratio of 2.0, but also removes one copy
	// https://computergraphics.stackexchange.com/questions/256/is-doing-multiple-gaussian-blurs-the-same-as-doing-one-larger-blur
	sigmaMx = sqrt((sigmaMx * sigmaMx) - (sigmaMn * sigmaMn));
	flt *inimg = (flt *)nim->data;
	int ret = nifti_smooth_gauss(nim, sigmaMn, sigmaMn, sigmaMn, kKernelWid);
	if (ret != 0) {
		printfx("Gaussian smooth failed.\n");
		return ret;
	}
	size_t mnBytes;
	size_t nvox4D = (size_t)nim->nvox;
	if (nii_mul_size(nvox4D, sizeof(flt), &mnBytes) != 0) {
		printfx("Difference of Gaussian: allocation size overflow.\n");
		return 1;
	}
	flt *imgMn = (flt *)malloc(mnBytes);
	if (!imgMn) {
		printfx("Difference of Gaussian: out of memory.\n");
		return 1;
	}
	xmemcpy(imgMn, inimg, mnBytes); // was a scalar copy loop
	ret = nifti_smooth_gauss(nim, sigmaMx, sigmaMx, sigmaMx, kKernelWid);
	if (ret != 0) {
		printfx("Gaussian smooth failed.\n");
		free(imgMn);
		return ret;
	}
	if (SigmammPos > SigmammNeg) {
		for (size_t i = 0; i < nvox4D; i++)
			inimg[i] = inimg[i] - imgMn[i];
	} else {
		for (size_t i = 0; i < nvox4D; i++)
			inimg[i] = imgMn[i] - inimg[i];
	}
	free(imgMn);
	if (orient >= 0)
		ret = nifti_zero_crossing(nim, orient);
#ifdef USING_TIMERS
	printfx("DoG time: %ld ms\n", timediff(startTime, clockMsec()));
#endif
	return ret;
} // nifti_dog()

/*
staticx int nifti_dogNew(nifti_image *nim, flt Sigmamm, flt SigmammNeg, int isEdge) {
//Only one Gaussian blur - faster in theory, but slower in practice (kernel reads out of cache, kernel must be adjusted for edges)
	#ifdef USING_TIMERS
	double startTime = clockMsec();
	#endif
	flt kKernelWid = 2.5; //ceil(2.5)
	int nvox3D = nim->nx * nim->ny * MAX(nim->nz, 1);
	if ((nvox3D < 3) || (nim->nx < 1) || (nim->ny < 1) || (nim->nz < 1) || (nim->datatype != DT_CALC)) {
		printfx("Image dimensions too small for Difference of Gaussian.\n");
		return 1;
	}
	int ret = nifti_smooth_gauss(nim, Sigmamm, Sigmamm, Sigmamm, kKernelWid);
	if (ret != 0) {
		printfx("Gaussian smooth failed.\n");
		return ret;
	}
	int nkernel = 0; //number of voxels in kernel
	int *kernel = NULL;
	kernel = make_kernel(nim, &nkernel, 3, 3, 3);
	//https://en.wikipedia.org/wiki/Discrete_Laplace_operator
	//27 point stencil
	// [2 3 2; 3 6 3; 2 3 2];
	// [3 6 3; 6 -88 6; 3 6 3];
	// [2 3 2; 3 6 3; 2 3 2];
	int kernelWeight = floor(INT_MAX / 88.0);
	int i = nkernel + nkernel + nkernel;
	//slice below
	kernel[i] = -2 * kernelWeight; i++;
	kernel[i] = -3 * kernelWeight; i++;
	kernel[i] = -2 * kernelWeight; i++;
	kernel[i] = -3 * kernelWeight; i++;
	kernel[i] = -6 * kernelWeight; i++;
	kernel[i] = -3 * kernelWeight; i++;
	kernel[i] = -2 * kernelWeight; i++;
	kernel[i] = -3 * kernelWeight; i++;
	kernel[i] = -2 * kernelWeight; i++;
	//current slice
	kernel[i] = -3 * kernelWeight; i++;
	kernel[i] = -6 * kernelWeight; i++;
	kernel[i] = -3 * kernelWeight; i++;
	kernel[i] = -6 * kernelWeight; i++;
	kernel[i] = 88 * kernelWeight; i++;
	kernel[i] = -6 * kernelWeight; i++;
	kernel[i] = -3 * kernelWeight; i++;
	kernel[i] = -6 * kernelWeight; i++;
	kernel[i] = -3 * kernelWeight; i++;
	//slice above
	kernel[i] = -2 * kernelWeight; i++;
	kernel[i] = -3 * kernelWeight; i++;
	kernel[i] = -2 * kernelWeight; i++;
	kernel[i] = -3 * kernelWeight; i++;
	kernel[i] = -6 * kernelWeight; i++;
	kernel[i] = -3 * kernelWeight; i++;
	kernel[i] = -2 * kernelWeight; i++;
	kernel[i] = -3 * kernelWeight; i++;
	kernel[i] = -2 * kernelWeight; i++;
	enum eOp op = fmeanzerok; //u22
	ret = nifti_kernel(nim, op, kernel, nkernel);
	free(kernel);
	if (isEdge)
		ret = nifti_zero_crossing(nim, 0);
	#ifdef USING_TIMERS
	printfx("DoG time: %ld ms\n", timediff(startTime, clockMsec()));
	#endif
	return ret;
}*/

#define NII_NEED_ARGS(n)                                                     \
	do {                                                                         \
		if ((argc - ac) < ((n) + 1)) {                                           \
			printfx("not enough arguments for '%s'\n", argv[ac]);                \
			goto fail;                                                           \
		}                                                                        \
	} while (0)

staticx int nifti_roi(nifti_image *nim, int xmin, int xsize, int ymin, int ysize, int zmin, int zsize, int tmin, int tsize) {
	// "fslmaths LAS -roi 3 32 0 40 0 40 0 5 f "
	int nt = nim->nvox / (nim->nx * nim->ny * nim->nz);
	if ((nim->nvox < 1) || (nt < 1))
		return 1;
	if (nim->datatype != DT_CALC)
		return 1;
	flt *f32 = (flt *)nim->data;
	// issue26:  Inputting -1 for a size will set it to the full image extent for that dimension.
	if (xsize < 0)
		xsize = nim->nx;
	if (ysize < 0)
		ysize = nim->ny;
	if (zsize < 0)
		zsize = nim->nz;
	if (tsize < 0)
		tsize = nim->nt;
	// if (neg_determ(nim))
	//	do something profound; //determinants do not seem to influence "-roi"?
	int xmax = xmin + xsize - 1;
	int ymax = ymin + ysize - 1;
	int zmax = zmin + zsize - 1;
	int tmax = tmin + tsize - 1;
	// printf("%d..%d", zmin, zmax);
	size_t i = 0;
	for (int t = 0; t < nt; t++) {
		int tOK = 1;
		if ((t < tmin) || (t > tmax))
			tOK = 0;
		for (int z = 0; z < nim->nz; z++) {
			int zOK = 1;
			if ((z < zmin) || (z > zmax))
				zOK = 0;
			for (int y = 0; y < nim->ny; y++) {
				int yOK = 1;
				if ((y < ymin) || (y > ymax))
					yOK = 0;
				for (int x = 0; x < nim->nx; x++) {
					int xOK = 1;
					if ((x < xmin) || (x > xmax))
						xOK = 0;
					if ((xOK == 0) || (yOK == 0) || (zOK == 0) || (tOK == 0))
						f32[i] = 0.0;
					i++;
				} // x
			} // y
		} // z
	} // t
	return 0;
}

staticx int nifti_sobel(nifti_image *nim, int isBinary) {
	// sobel is simply one kernel pass per dimension.
	//  this could be achieved with successive passes of "-kernel"
	//  here it is done in a single pass for cache efficiency
	//  https://en.wikipedia.org/wiki/Sobel_operator
	int vox3D = nim->nx * nim->ny * MAX(nim->nz, 1);
	if (nim->datatype != DT_CALC)
		return 1;
	int nvol = nim->nvox / vox3D;
	int numk = 6;											   // center voxel and all its neighbors
	int *kx = (int *)malloc((numk * 4) * sizeof(int)); // 4 values: offset, xpos, ypos, weight
	int *ky = (int *)malloc((numk * 4) * sizeof(int)); // 4 values: offset, xpos, ypos, weight
	int *kz = (int *)malloc((numk * 4) * sizeof(int)); // 4 values: offset, xpos, ypos, weight
	if (!kx || !ky || !kz) { // written unchecked below; numk is 6, so no overflow check needed
		free(kx);
		free(ky);
		free(kz);
		printfx("sobel failed to allocate the neighbour kernels\n");
		return 1;
	}
	int i = 0;
	for (int x = 0; x <= 1; x++)
		for (int y = -1; y <= 1; y++) {
			int sgn = (2 * x) - 1; //-1 or +1
			int weight = sgn * (2 - abs(y));
			// kx compare left and right
			kx[i + numk] = (2 * x) - 1;								  // left/right wrap
			kx[i + numk + numk] = y;								  // anterior/posterior wrap
			kx[i] = kx[i + numk] + (kx[i + numk + numk] * (nim->nx)); // voxel offset
			kx[i + numk + numk + numk] = weight;					  // weight
			// ky compare anterior and posterior
			ky[i + numk] = y;										  // left/right wrap
			ky[i + numk + numk] = (2 * x) - 1;						  // anterior/posterior wrap
			ky[i] = ky[i + numk] + (ky[i + numk + numk] * (nim->nx)); // voxel offset
			ky[i + numk + numk + numk] = weight;					  // weight
			// kz superior/inferior
			kz[i + numk] = y;								 // left/right wrap
			kz[i + numk + numk] = 0;						 // anterior/posterior wrap
			kz[i] = y + (((2 * x) - 1) * nim->nx * nim->ny); // voxel offset
			kz[i + numk + numk + numk] = weight;			 // weight
			// printf("x%d y%d wt%d\n", kx[i+numk], kx[i+numk+numk], kx[i+numk+numk+numk]);
			// printf("x%d y%d wt%d\n", ky[i+numk], ky[i+numk+numk], ky[i+numk+numk+numk]);
			i++;
		} // for y
	flt *i32 = (flt *)nim->data; // input volumes
	int oom = 0;
#pragma omp parallel for reduction(| : oom)
	for (int v = 0; v < nvol; v++) {
		flt *iv32 = i32 + (v * vox3D);
		size_t ibytes;
		if (nii_mul_size((size_t)vox3D, sizeof(flt), &ibytes)) {
			oom = 1;
			continue;
		}
		flt *imgin = (flt *)malloc(ibytes); // input values prior to blur
		if (!imgin) {
			oom = 1;
			continue; // `continue`, never `break`: cannot branch out of a worksharing loop
		}
		// edge information:
		flt mx = 0.0;
		// imgdir is ONLY read under `if (isBinary)`, so it is allocated only there. It used to
		// be allocated unconditionally -- vox3D bytes per thread of pure waste and pure failure
		// surface on the plain -sobel path. Same over-allocation class as the nifti_fillh bug.
		uint8_t *imgdir = NULL; // image direction (binary mode only)
		if (isBinary) {
			imgdir = (uint8_t *)calloc((size_t)vox3D, sizeof(uint8_t)); // == malloc + memset 0
			if (!imgdir) {
				free(imgin);
				oom = 1;
				continue;
			}
		}

		xmemcpy(imgin, iv32, vox3D * sizeof(flt));
		int i = 0;
		for (int z = 0; z < nim->nz; z++)
			for (int y = 0; y < nim->ny; y++)
				for (size_t x = 0; x < nim->nx; x++) {
					// compute z gradient
					flt gx = 0.0f;
					for (size_t k = 0; k < numk; k++) {
						size_t vx = i + kx[k];
						if ((vx < 0) || (vx >= vox3D))
							continue;
						// next handle edge cases
						int dx = x + kx[k + numk];
						if ((dx < 0) || (dx >= nim->nx))
							continue; // wrapped left-right
						int dy = y + kx[k + numk + numk];
						if ((dy < 0) || (dy >= nim->ny))
							continue; // wrapped anterior-posterior
						gx += imgin[vx] * kx[k + numk + numk + numk];
					} // for k
					// compute y gradient
					flt gy = 0.0f;
					for (size_t k = 0; k < numk; k++) {
						size_t vx = i + ky[k];
						if ((vx < 0) || (vx >= vox3D))
							continue;
						// next handle edge cases
						int dx = x + ky[k + numk];
						if ((dx < 0) || (dx >= nim->nx))
							continue; // wrapped left-right
						int dy = y + ky[k + numk + numk];
						if ((dy < 0) || (dy >= nim->ny))
							continue; // wrapped anterior-posterior
						gy += imgin[vx] * ky[k + numk + numk + numk];
					} // for k
					// compute z gradient
					flt gz = 0.0f; // always 0 for 2D, we could add conditional to skip but optimize for 3D
					for (size_t k = 0; k < numk; k++) {
						size_t vx = i + kz[k];
						if ((vx < 0) || (vx >= vox3D))
							continue;
						// next handle edge cases
						int dx = x + kz[k + numk];
						if ((dx < 0) || (dx >= nim->nx))
							continue; // wrapped left-right
						int dy = y + kz[k + numk + numk];
						if ((dy < 0) || (dy >= nim->ny))
							continue; // wrapped anterior-posterior
						gz += imgin[vx] * kz[k + numk + numk + numk];
					} // for k
					gx = sqr(gx);
					gy = sqr(gy);
					gz = sqr(gz);
					iv32[i] = sqrt(gx + gy + gz);
					if (isBinary) {
						mx = MAX(mx, iv32[i]);
						if ((gx > gy) && (gx > gz))
							imgdir[i] = 1; // left/right gradient is strongest
						else if (gy > gz)
							imgdir[i] = 2; // anterior/posterior gradient is strongest
						else
							imgdir[i] = 3; // superior/inferior gradient is strongest (or tie)
					}
					i++;
				} // for x
		if (isBinary) {
			// magnitude in range 0..1, zero voxels below threshold
			float scale = 1.0;
			if (mx > 0.0)
				scale = 1.0 / mx;
			float thresh = 0.1;
			for (int vx = 0; vx < vox3D; vx++) {
				imgin[vx] = iv32[vx] * scale;
				if (imgin[vx] < thresh) {
					imgin[vx] = 0.0;
					continue;
				}
			}
			// zero output: we will not set border voxels
			memset(iv32, 0, vox3D * sizeof(flt));
			//
			int nx = nim->nx;
			int nxy = nx * nim->ny;
			for (int z = 1; z < (nim->nz - 1); z++)
				for (int y = 1; y < (nim->ny - 1); y++)
					for (size_t x = 1; x < (nim->nx - 1); x++) {
						int vx = x + (y * nx) + (z * nxy);
						float val = imgin[vx];
						if (val == 0.0)
							continue;
						float mxX = MAX(imgin[vx - 1], imgin[vx + 1]);
						float mxY = MAX(imgin[vx - nx], imgin[vx + nx]);
						float mxZ = MAX(imgin[vx - nxy], imgin[vx + nxy]);
						if ((imgdir[vx] == 1) && (val > mxX) && ((mxY > 0.0) || (mxZ > 0.0))) // left/right gradient
							iv32[vx] = 1.0;
						else if ((imgdir[vx] == 2) && (val > mxY) && ((mxX > 0.0) || (mxZ > 0.0))) // anterior/posterior gradient
							iv32[vx] = 1.0;
						else if ((val > mxZ) && ((mxX > 0.0) || (mxY > 0.0))) // head/foot gradient
							iv32[vx] = 1.0;
					}
		} // if isBinary
		free(imgdir);
		free(imgin);
	} // for each volume
	// Header rescaling, hoisted OUT of the parallel loop. These four shared fields used to be
	// assigned by EVERY worker iteration: a data race, and writing identical values does not
	// make concurrent non-atomic writes defined C. Done once, after the loop, and only if the
	// run succeeded -- a failed run returns below without publishing anything anyway.
	if (isBinary && !oom) {
		nim->scl_inter = 0.0;
		nim->scl_slope = 1.0;
		nim->cal_min = 0.0;
		nim->cal_max = 1.0;
	}
	free(kx); // freed BEFORE the oom report so the error path does not leak them
	free(ky);
	free(kz);
	if (oom) {
		printfx("sobel failed to allocate thread scratch memory\n");
		return 1;
	}
	return 0;
} // nifti_sobel()

staticx int nifti_subsamp2(nifti_image *nim, int offc) {
	// naive downsampling: this is provided purely to mimic the behavior of fslmaths
	//  see https://nbviewer.jupyter.org/urls/dl.dropbox.com/s/s0nw827nc4kcnaa/Aliasing.ipynb
	//  no anti-aliasing filter https://en.wikipedia.org/wiki/Image_scaling
	int invox3D = nim->nx * nim->ny * MAX(nim->nz, 1);
	// int indim[5];
	// for (int i = 1; i < 5; i++)
	//	indim[i] = MAX(nim->dim[i], 1);
	int nvol = nim->nvox / invox3D;
	int x_odd = nim->nx % 2;
	if ((nim->nvox < 1) || (nvol < 1))
		return 1;
	if (nim->datatype != DT_CALC)
		return 1;
	int nx = ceil(nim->nx * 0.5);
	int ny = ceil(nim->ny * 0.5);
	int nz = ceil(nim->nz * 0.5);
	if ((nx == nim->nx) && (ny == nim->ny) && (nz == nim->nz))
		return 0;
	size_t xyOut, nvox3DSize;
	if (nii_mul_size((size_t)nx, (size_t)ny, &xyOut) ||
		nii_mul_size(xyOut, (size_t)nz, &nvox3DSize) ||
		nvox3DSize > INT_MAX) {
		printfx("subsamp2 failed: image dimensions are too large\n");
		return 1;
	}
	int nvox3D = (int)nvox3DSize;
	size_t outCount;
	if (nii_mul_size((size_t)nvox3D, (size_t)nvol, &outCount))
		return 1;
	if (outCount > INT_MAX) {
		printfx("subsamp2 failed: image dimensions are too large\n");
		return 1;
	}
	flt *i32 = (flt *)nim->data;
	void *dat = (void *)nii_calloc(outCount, sizeof(flt));
	if (dat == NULL) {
		printfx("subsamp2 failed to allocate memory\n");
		return 1;
	}
	flt *o32 = (flt *)dat;
	int x_flip = 0;
	if (!neg_determ(nim))
		x_flip = 1;
	if (offc) {
		size_t wtBytes;
		if (nii_mul_size(outCount, sizeof(int), &wtBytes)) {
			free(dat);
			return 1;
		}
		int *wt = (int *)malloc(wtBytes); // weight, just for edges
		if (wt == NULL) {
			free(dat);
			printfx("subsamp2 failed to allocate memory\n");
			return 1;
		}
		for (int i = 0; i < (nvox3D * nvol); i++) {
			wt[i] = 0;
			o32[i] = 0.0;
		}
		int boost = 0;
		if ((x_odd) && (x_flip))
			boost = 1;
		size_t i = 0;
		for (int v = 0; v < nvol; v++) {
			size_t vo = v * nvox3D; // volumes do not get reduced
			for (int z = 0; z < nim->nz; z++) {
				size_t zo = vo + ((z / 2) * ny * nx);
				for (int y = 0; y < nim->ny; y++) {
					size_t yo = zo + ((y / 2) * nx);
					for (int x = 0; x < nim->nx; x++) {
						size_t xo = yo + ((x + boost) / 2);
						wt[xo]++;
						o32[xo] += i32[i];
						i++;

					} // x
				} // y
			} // z
		} // vol
		for (int i = 0; i < (nvox3D * nvol); i++)
			if (wt[i] > 0)
				o32[i] /= wt[i];
		free(wt);
	} else {														   // if subsamp2offc else subsamp2
		int numk = 27;												   // center voxel and all its neighbors
		int *kernel = (int *)malloc((numk * 4) * sizeof(int)); // 4 values: offset, xpos, ypos, weight
		if (kernel == NULL) {
			free(dat);
			printfx("subsamp2 failed to allocate memory\n");
			return 1;
		}
		int i = 0;
		for (int z = -1; z <= 1; z++)
			for (int y = -1; y <= 1; y++)
				for (int x = -1; x <= 1; x++) {
					kernel[i] = x + (y * nim->nx) + (z * nim->nx * nim->ny);
					kernel[i + numk] = x;													 // left-right wrap detection
					kernel[i + numk + numk] = y;											 // anterior-posterior wrap detection
					kernel[i + numk + numk + numk] = 8 / (pow(2, sqr(x) + sqr(y) + sqr(z))); // kernel weight
					i++;
				}
		int boost = 0;
		// if ((xflip == 1) && (odd == 0)) boost = 1;
		if ((x_flip == 1) && (x_odd == 0))
			boost = 1;
		// printf("boost %d\n", boost);
		size_t nvox3Din = nim->nx * nim->ny * nim->nz;
		size_t o = 0;
		for (int v = 0; v < nvol; v++) {
			size_t vi = v * nvox3Din;
			for (int z = 0; z < nz; z++) {
				int zi = (2 * z * nim->nx * nim->ny);
				// printf("%zu \n", zi);
				for (int y = 0; y < ny; y++) {
					int yy = y + y; // y*2 input y
					int yi = zi + (yy * nim->nx);
					for (int x = 0; x < nx; x++) {
						// int xx = x+x+xflip; //x*2 input x
						int xx = x + x + boost; // x*2 input x
						int xi = yi + xx;
						// flt sum = 0.0;
						// flt wt = 0.0;
						double sum = 0.0;
						double wt = 0.0;
						for (int k = 0; k < numk; k++) {
							if ((xi + kernel[k]) < 0)
								continue;				 // position would be less than 0 - outside volume, avoid negative values in size_t
							size_t pos = xi + kernel[k]; // offset
							if (pos >= nvox3Din)
								continue; // position outside volume, e.g. slice above top of volume
							int xin = xx + kernel[k + numk];
							if ((xin < 0) || (xin >= nim->nx))
								continue; // wrap left or right
							int yin = yy + kernel[k + numk + numk];
							if ((yin < 0) || (yin >= nim->ny))
								continue; // wrap anterior or posterior
							flt w = kernel[k + numk + numk + numk];
							wt += w;
							sum += i32[vi + pos] * w;
						}
						// if (wt > 0.0) //no need to check: every voxel has at least one contributor (itself)
						o32[o] = sum / wt;
						// else {
						//	o32[o] = 666.6;
						o++;

					} // x
				} // y
			} // z
		} // vol
		free(kernel);
	} // if subsamp2offc else subsamp2
	nim->nvox = nvox3D * nvol;
	nim->nx = nx;
	nim->ny = ny;
	nim->nz = nz;
	// nim->dim[1] = nx;
	// nim->dim[2] = ny;
	// nim->dim[3] = nz;
	nim->dx *= 2;
	nim->dy *= 2;
	nim->dz *= 2;
	// nim->pixdim[1] *= 2;
	// nim->pixdim[2] *= 2;
	// nim->pixdim[3] *= 2;
	// adjust origin
	mat44 m = xform(nim);
	vec4 vx = setVec4(0, 0, 0);
	vec4 pos = nifti_vect44mat44_mul(vx, m);
	// vx = setVec4(0.5,0.5,0.5);
	// vx = setVec4(1.0,0.0,0.0);
	if (offc) {
		// printf("%d flip odd %d\n", x_flip, x_odd);
		if ((x_odd) && (x_flip))
			vx = setVec4(-0.5, -0.5, -0.5); // subsamp2offc
		else
			vx = setVec4(0.5, 0.5, 0.5); // subsamp2offc
		// if (!xflip) {
		//	vx = setVec4(0.5,0.5,0.5);
		//	printf("y\n");
		// }
	} else {
		if (x_odd)
			vx = setVec4(0, 0, 0); // subsamp2
		else
			vx = setVec4(1, 0, 0); // subsamp2
		if (!x_flip)
			vx = setVec4(0, 0, 0);
	}
	vec4 pos1 = nifti_vect44mat44_mul(vx, m);
	vx = setVec4(pos1.v[0] - pos.v[0], pos1.v[1] - pos.v[1], pos1.v[2] - pos.v[2]);
	m.m[0][3] += vx.v[0];
	m.m[1][3] += vx.v[1];
	m.m[2][3] += vx.v[2];
	// scale spatial transform
	for (int i = 0; i < 3; i++)
		for (int j = 0; j < 3; j++)
			m.m[i][j] *= 2;
	// apply to both sform and qform in case VTK user
	for (int i = 0; i < 4; i++)
		for (int j = 0; j < 4; j++) {
			nim->sto_xyz.m[i][j] = m.m[i][j];
			nim->qto_xyz.m[i][j] = m.m[i][j];
		}
	free(nim->data);
	nim->data = dat;
	return 0;
}

// Robust field-of-view head truncation (emulates FSL robustfov; clean-room from a
// functional spec). Detects the superior-inferior (head-foot) voxel axis from the
// spatial transform (sform/qform, higher code, sform on ties), finds the top of the
// head from the per-slice intensity variance in a central sagittal slab, then keeps
// `fovmm` mm of slices below it (default 170 mm), discarding superior air and the
// lower head/neck. Removes slices and shifts the sform/qform translation so the kept
// data stays at the same physical location.
staticx int nifti_robustfov(nifti_image *nim, double fovmm) {
	if (nim->datatype != DT_CALC)
		return 1;
	if (!isfinite(fovmm) || fovmm <= 0.0) // reject NaN/Inf/non-positive (cast to int later)
		fovmm = 170.0;
	// dimensions are int64 in NIfTI-2; the crop indexing below uses int, so reject any
	// header whose spatial dims do not fit (guards against truncation / undersized buffers)
	if ((nim->nx > INT_MAX) || (nim->ny > INT_MAX) || (MAX(nim->nz, 1) > INT_MAX) || (nim->nx < 1) || (nim->ny < 1))
		return 1;
	int dim[3] = {(int)nim->nx, (int)nim->ny, (int)MAX(nim->nz, 1)};
	double pix[3] = {nim->dx, nim->dy, nim->dz};
	size_t nvox3D = (size_t)dim[0] * dim[1] * dim[2];
	if (nvox3D < 1)
		return 1;
	size_t nvoltmp = nim->nvox / nvox3D;
	if ((nvoltmp < 1) || (nvox3D * nvoltmp != (size_t)nim->nvox) || (nvoltmp > INT_MAX))
		return 1; // refuse ragged/overflowing geometry rather than under-allocate
	int nvol = (int)nvoltmp;
	// choose transform: higher xform code, sform on ties; fall back to xform()
	nifti_dmat44 M;
	if ((nim->sform_code >= nim->qform_code) && (nim->sform_code > 0))
		M = nim->sto_xyz;
	else if (nim->qform_code > 0)
		M = nim->qto_xyz;
	else {
		mat44 f = xform(nim);
		for (int i = 0; i < 4; i++)
			for (int j = 0; j < 4; j++)
				M.m[i][j] = f.m[i][j];
	}
	// Compare *direction* cosines, not raw matrix columns: the columns carry voxel
	// scale, so on anisotropic/oblique data a large voxel size could otherwise dominate
	// the axis choice. Normalize each spatial column by its norm first.
	double cn[3];
	for (int a = 0; a < 3; a++) {
		cn[a] = sqrt(M.m[0][a] * M.m[0][a] + M.m[1][a] * M.m[1][a] + M.m[2][a] * M.m[2][a]);
		if (cn[a] <= 0.0) cn[a] = 1.0;
	}
	// voxel axis whose direction is closest to world Z (superior+) is head-foot; among
	// the rest, the one closest to world X (R) is left-right (remaining = anterior-posterior)
	int siax = 0;
	double bz = fabs(M.m[2][0]) / cn[0];
	for (int a = 1; a < 3; a++)
		if (fabs(M.m[2][a]) / cn[a] > bz) { bz = fabs(M.m[2][a]) / cn[a]; siax = a; }
	int lrax = -1;
	double bx = -1.0;
	for (int a = 0; a < 3; a++)
		if ((a != siax) && (fabs(M.m[0][a]) / cn[a] > bx)) { bx = fabs(M.m[0][a]) / cn[a]; lrax = a; }
	int oax = 3 - siax - lrax; // remaining (anterior-posterior) axis
	double pol = (M.m[2][siax] >= 0.0) ? 1.0 : -1.0; // +: increasing index -> superior
	int nSI = dim[siax];
	double pixSI = (pix[siax] > 0.0) ? pix[siax] : 1.0;
	size_t stride[3] = {1, (size_t)dim[0], (size_t)dim[0] * dim[1]};
	// central 40% of left-right extent
	int lo = (int)round(dim[lrax] * 0.30), hi = (int)round(dim[lrax] * 0.70);
	if (hi <= lo) { lo = 0; hi = dim[lrax]; }
	// per-slice variance of central sagittal slab (volume 0)
	flt *img = (flt *)nim->data;
	double *var = (double *)calloc(nSI, sizeof(double));
	if (!var)
		return 1;
	for (int s = 0; s < nSI; s++) {
		double sum = 0.0, sum2 = 0.0;
		long cnt = 0;
		for (int l = lo; l < hi; l++)
			for (int o = 0; o < dim[oax]; o++) {
				double val = img[s * stride[siax] + (size_t)l * stride[lrax] + (size_t)o * stride[oax]];
				sum += val;
				sum2 += val * val;
				cnt++;
			}
		var[s] = (cnt > 0) ? (sum2 / cnt - (sum / cnt) * (sum / cnt)) : 0.0;
	}
	// Z_top = most superior slice whose variance exceeds 1% of the peak (head enters
	// from the air side), plus a ~2 mm superior buffer to keep the scalp.
	double mx = 0.0;
	for (int s = 0; s < nSI; s++)
		if (var[s] > mx) mx = var[s];
	double thresh = 0.01 * mx;
	int ztop = -1;
	if (pol > 0) {
		for (int s = nSI - 1; s >= 0; s--) if (var[s] > thresh) { ztop = s; break; }
	} else {
		for (int s = 0; s < nSI; s++) if (var[s] > thresh) { ztop = s; break; }
	}
	free(var);
	if (ztop < 0)
		return 0; // no signal found; leave image unchanged
	int buf = (int)round(2.0 / pixSI);
	ztop += (pol > 0) ? buf : -buf;
	if (ztop < 0) ztop = 0;
	if (ztop > nSI - 1) ztop = nSI - 1;
	double nkd = round(fovmm / pixSI);
	if (!isfinite(nkd) || nkd >= (double)nSI)
		return 0; // requested FOV spans the whole image (or is absurdly large); nothing to crop
	if (nkd < 1.0) nkd = 1.0;
	int nkeep = (int)nkd; // safe: 1 <= nkd < nSI, so within int range
	int start, end;
	if (pol > 0) { end = ztop; start = end - nkeep + 1; }
	else { start = ztop; end = start + nkeep - 1; }
	if (start < 0) start = 0;
	if (end > nSI - 1) end = nSI - 1;
	nkeep = end - start + 1;
	if (nkeep >= nSI)
		return 0;
#ifdef ROBUSTFOV_VERBOSE // compile with -DROBUSTFOV_VERBOSE for diagnostics; silent otherwise
	printfx("robustfov: head-foot axis %d (polarity %s), keeping %d of %d slices (%g mm)\n",
		siax, (pol > 0) ? "+" : "-", nkeep, nSI, nkeep * pixSI);
#endif
	// crop along siax keeping [start..end] for every volume
	int nd[3] = {dim[0], dim[1], dim[2]};
	nd[siax] = nkeep;
	size_t nnew3D = (size_t)nd[0] * nd[1] * nd[2];
	size_t ns[3] = {1, (size_t)nd[0], (size_t)nd[0] * nd[1]};
	// checked allocation: peak memory here is input + cropped output, so a near-whole-image
	// crop can fail. The copy loop fills every output voxel, so no zero-init is needed.
	// MUST be plain malloc, NOT _mm_malloc: this buffer becomes nim->data and is released
	// by the NIfTI library's nifti_image_free() with plain free(). On glibc/macOS
	// _mm_malloc() resolves to posix_memalign(), whose result IS free()-able, so the
	// mismatch was silent there; on MSVC _mm_malloc() resolves to _aligned_malloc(),
	// which MUST be paired with _aligned_free()/_mm_free() — plain free() on it corrupts
	// the heap (STATUS_HEAP_CORRUPTION 0xC0000374 at teardown). A freshly read image's
	// nim->data is only malloc-aligned anyway, so downstream ops already tolerate it.
	flt *out = (flt *)malloc(nnew3D * nvol * sizeof(flt));
	if (!out)
		return 1; // allocation failed; input image left unchanged
	for (int v = 0; v < nvol; v++)
		for (int z = 0; z < nd[2]; z++)
			for (int y = 0; y < nd[1]; y++)
				for (int x = 0; x < nd[0]; x++) {
					int ic[3] = {x, y, z};
					ic[siax] += start;
					size_t ii = v * nvox3D + (size_t)ic[0] * stride[0] + (size_t)ic[1] * stride[1] + (size_t)ic[2] * stride[2];
					size_t oo = v * nnew3D + (size_t)x * ns[0] + (size_t)y * ns[1] + (size_t)z * ns[2];
					out[oo] = img[ii];
				}
	// shift sform & qform translation so kept voxels keep their world coordinates
	for (int i = 0; i < 3; i++) {
		nim->sto_xyz.m[i][3] += start * nim->sto_xyz.m[i][siax];
		nim->qto_xyz.m[i][3] += start * nim->qto_xyz.m[i][siax];
	}
	// the qform is written from qoffset_*, not qto_xyz, so update those too
	nim->qoffset_x = nim->qto_xyz.m[0][3];
	nim->qoffset_y = nim->qto_xyz.m[1][3];
	nim->qoffset_z = nim->qto_xyz.m[2][3];
	// keep the inverse transforms consistent for any chained operation
	nim->sto_ijk = nifti_dmat44_inverse(nim->sto_xyz);
	nim->qto_ijk = nifti_dmat44_inverse(nim->qto_xyz);
	// slice-timing indices no longer reference valid slices after cropping
	nim->slice_start = 0;
	nim->slice_end = 0;
	nim->nx = nd[0];
	nim->ny = nd[1];
	nim->nz = nd[2];
	nim->dim[1] = nd[0];
	nim->dim[2] = nd[1];
	nim->dim[3] = nd[2];
	nim->nvox = nnew3D * nvol;
	free(nim->data);
	nim->data = out;
	return 0;
}

staticx int nifti_resize(nifti_image *nim, flt zx, flt zy, flt zz, int interp_method) {
	// see AFNI's 3dresample
	// better than fslmaths: fslmaths can not resample 4D data
	//  time 3dresample -dxyz 4.8 4.8 4.8 -rmode Linear -prefix afni.nii -input rest.nii
	//  time ./sm rest.nii -subsamp2 out.nii
	// However, aliasing artifacts
	//  time 3dresample -dxyz 4.8 4.8 4.8 -rmode Linear -prefix afni2.nii -input zoneplate3d_129.nii
	size_t inXY, invox3DSize;
	if (nii_mul_size((size_t)nim->nx, (size_t)nim->ny, &inXY) ||
		nii_mul_size(inXY, (size_t)nim->nz, &invox3DSize) ||
		invox3DSize > INT_MAX)
		return 1;
	int invox3D = (int)invox3DSize;
	int nvol = nim->nvox / invox3D;
	if ((nim->nvox < 1) || (nvol < 1))
		return 1;
	if (nim->datatype != DT_CALC)
		return 1;
	int nx = ceil(nim->nx * zx);
	int ny = ceil(nim->ny * zy);
	int nz = ceil(nim->nz * zz);
	if (nx < 1 || ny < 1 || nz < 1)
		return 1;
	if ((nx == nim->nx) && (ny == nim->ny) && (nz == nim->nz))
		return 0;
	size_t outXY, nvox3DSize, outCount;
	if (nii_mul_size((size_t)nx, (size_t)ny, &outXY) ||
		nii_mul_size(outXY, (size_t)nz, &nvox3DSize) ||
		nii_mul_size(nvox3DSize, (size_t)nvol, &outCount) ||
		nvox3DSize > INT_MAX || outCount > INT_MAX) {
		printfx("resize failed: image dimensions are too large\n");
		return 1;
	}
	int nvox3D = (int)nvox3DSize;
	flt *i32 = (flt *)nim->data;
	void *dat = (void *)nii_calloc(outCount, sizeof(flt));
	if (dat == NULL) {
		printfx("resize failed to allocate memory\n");
		return 1;
	}
	flt *o32 = (flt *)dat;
	int oom = 0;
#pragma omp parallel for reduction(| : oom)
	for (int v = 0; v < nvol; v++) {
		flt *iv32 = i32 + (v * invox3D);
		// reduce in X: half the width: 1/2 input file size
		size_t imgxCount, imgxBytes;
		if (nii_mul_size((size_t)nx, (size_t)nim->ny, &imgxCount) ||
			nii_mul_size(imgxCount, (size_t)nim->nz, &imgxCount) ||
			nii_mul_size(imgxCount, sizeof(flt), &imgxBytes)) {
			oom = 1;
			continue;
		}
		flt *imgx = (flt *)malloc(imgxBytes); // input values prior to blur
		if (imgx == NULL) {
			oom = 1;
			continue;
		}
		if (nx == nim->nx)														 // no change in x dimension
			xmemcpy(imgx, iv32, nx * nim->ny * nim->nz * sizeof(flt));
		else {
			CLIST *contrib = createFilter(nim->nx, nx, interp_method);
			if (contrib == NULL) {
				free(imgx);
				oom = 1;
				continue;
			}
			size_t i = 0;
			for (size_t y = 0; y < (nim->ny * nim->nz); y++) {
				for (int x = 0; x < nx; x++) {
					flt weight = 0.0;
					for (int j = 0; j < contrib[x].n; j++)
						weight += iv32[contrib[x].p[j].pixel] * contrib[x].p[j].weight;
					imgx[i++] = weight;
				}
				iv32 += nim->nx;
			} // for y
			for (i = 0; i < nx; i++)
				free(contrib[i].p);
			free(contrib);
		}
		// reduce in Y: half the height: 1/4 input size
		size_t imgyCount, imgyBytes;
		if (nii_mul_size((size_t)nx, (size_t)ny, &imgyCount) ||
			nii_mul_size(imgyCount, (size_t)nim->nz, &imgyCount) ||
			nii_mul_size(imgyCount, sizeof(flt), &imgyBytes)) {
			free(imgx);
			oom = 1;
			continue;
		}
		flt *imgy = (flt *)malloc(imgyBytes); // input values prior to blur
		if (imgy == NULL) {
			free(imgx);
			oom = 1;
			continue;
		}
		if (ny == nim->ny)													// no change in y dimension
			xmemcpy(imgy, imgx, nx * ny * nim->nz * sizeof(flt));
		else {
			CLIST *contrib = createFilter(nim->ny, ny, interp_method);
			size_t inyBytes;
			flt *iny = NULL;
			if (contrib == NULL || nii_mul_size((size_t)nim->ny, sizeof(flt), &inyBytes) ||
				(iny = (flt *)malloc(inyBytes)) == NULL) {
				if (contrib != NULL) {
					for (int i = 0; i < ny; i++)
						free(contrib[i].p);
					free(contrib);
				}
				free(imgy);
				free(imgx);
				oom = 1;
				continue;
			}
			for (int z = 0; z < nim->nz; z++) {
				for (int x = 0; x < nx; x++) {
					int yo = (z * nx * ny) + x;		 // output
					int yi = (z * nx * nim->ny) + x; // input
					for (int j = 0; j < nim->ny; j++) {
						// iny[j] = imgx[yi+(j*nx)];
						iny[j] = imgx[yi];
						yi += nx;
					}
					for (int y = 0; y < ny; y++) {
						flt weight = 0.0;
						for (int j = 0; j < contrib[y].n; j++)
							weight += iny[contrib[y].p[j].pixel] * contrib[y].p[j].weight;
						// weight = y;
						imgy[yo] = weight;
						yo += nx;
					} // y
				} // x
			} // z
			free(iny);
			for (int i = 0; i < ny; i++)
				free(contrib[i].p);
			free(contrib);
		}
		free(imgx);
		// reduce in Z
		flt *ov32 = o32 + (v * nvox3D);
		if (nz == nim->nz) // no change in x dimension
			xmemcpy(ov32, imgy, nx * ny * nz * sizeof(flt));
		else {
			CLIST *contrib = createFilter(nim->nz, nz, interp_method);
			size_t inzBytes;
			flt *inz = NULL;
			if (contrib == NULL || nii_mul_size((size_t)nim->nz, sizeof(flt), &inzBytes) ||
				(inz = (flt *)malloc(inzBytes)) == NULL) {
				if (contrib != NULL) {
					for (int i = 0; i < nz; i++)
						free(contrib[i].p);
					free(contrib);
				}
				free(imgy);
				oom = 1;
				continue;
			}
			int nxy = nx * ny;
			for (int y = 0; y < ny; y++) {
				for (int x = 0; x < nx; x++) {
					int zo = x + (y * nx); // output offset
					int zi = x + (y * nx); // input offset
					for (int j = 0; j < nim->nz; j++) {
						inz[j] = imgy[zi];
						zi += nxy;
					}
					for (int z = 0; z < nz; z++) {
						// for (int j = 0; j < nim->nz; j++)
						//	inz[j] = imgy[zi+(j*nx*ny)];
						flt weight = 0.0;
						for (int j = 0; j < contrib[z].n; j++)
							weight += inz[contrib[z].p[j].pixel] * contrib[z].p[j].weight;
						// weight = y;
						ov32[zo] = weight;
						zo += nx * ny;
					} // for z
				} // for x
			} // for y
			free(inz);
			for (int i = 0; i < nz; i++)
				free(contrib[i].p);
			free(contrib);
		}
		free(imgy);
	} // for v
	if (oom) {
		free(dat);
		printfx("resize failed to allocate memory\n");
		return 1;
	}
	nim->nvox = nvox3D * nvol;
	nim->nx = nx;
	nim->ny = ny;
	nim->nz = nz;
	// nim->dim[1] = nx;
	// nim->dim[2] = ny;
	// nim->dim[3] = nz;
	nim->dx /= zx;
	nim->dy /= zy;
	nim->dz /= zz;
	// nim->pixdim[1] /= zx;
	// nim->pixdim[2] /= zy;
	// nim->pixdim[3] /= zz;
	// adjust origin - again, just like fslmaths
	mat44 m = xform(nim);
	m.m[0][0] /= zx;
	m.m[1][0] /= zx;
	m.m[2][0] /= zx;
	m.m[0][1] /= zy;
	m.m[1][1] /= zy;
	m.m[2][1] /= zy;
	m.m[0][2] /= zz;
	m.m[1][2] /= zz;
	m.m[2][2] /= zz;
	for (int i = 0; i < 4; i++) // transform BOTH sform and qform (e.g. ANTs/ITK user)
		for (int j = 0; j < 4; j++) {
			nim->sto_xyz.m[i][j] = m.m[i][j];
			nim->qto_xyz.m[i][j] = m.m[i][j];
		}
	free(nim->data);
	nim->data = dat;
	return 0;
} // nifti_resize()

staticx int essentiallyEqual(float a, float b) {
	int an = isnanx(a), bn = isnanx(b);
	if (an || bn)
		return an && bn;   // equal ONLY if BOTH nan (one-sided nan must differ; nan != nan in C)
	// ±inf: fabs(a-b) is nan (inf-inf) or inf, which the relative test below mishandles
	// (inf<=inf would read as equal). Treat inf explicitly: equal only if identical sign.
	if (fabsf(a) > FLT_MAX || fabsf(b) > FLT_MAX)
		return (a == b);   // +inf==+inf / -inf==-inf equal; +inf/-inf/finite mixes differ
	return fabs(a - b) <= ((fabs(a) > fabs(b) ? fabs(b) : fabs(a)) * epsilon);
} // essentiallyEqual()

staticx int nifti_binary_power(nifti_image *nim, double v) {
	// clone operations from ANTS ImageMath: power
	// https://manpages.debian.org/jessie/ants/ImageMath.1.en.html
	if (nim->nvox < 1)
		return 1;
	if (nim->datatype != DT_CALC)
		return 1;
	// flt fv = v;
	flt *f32 = (flt *)nim->data;
	for (size_t i = 0; i < nim->nvox; i++)
		f32[i] = pow(f32[i], v);
	return 0;
} // nifti_binary_power()

struct sortIdx {
	flt val;
	int idx;
};

// Comparator-free heapsort of sortIdx by .val (ascending), O(n log n) in place.
// Avoids qsort()'s per-comparison call_indirect (a WASM penalty); used for -rank/
// -ranknorm (per-voxel over time) and -roc. Same sorted values as qsort; equal
// .val order is unspecified (as with qsort), which does not change -roc output
// (it reports at value-change boundaries) and only reorders tied ranks.
staticx void heapsort_sortIdx(struct sortIdx *a, int n) {
	for (int s = n / 2 - 1; s >= 0; s--) {
		int r = s;
		for (;;) {
			int c = 2 * r + 1; if (c >= n) break;
			if (c + 1 < n && a[c + 1].val > a[c].val) c++;
			if (a[r].val >= a[c].val) break;
			struct sortIdx t = a[r]; a[r] = a[c]; a[c] = t; r = c;
		}
	}
	for (int e = n - 1; e > 0; e--) {
		struct sortIdx t = a[0]; a[0] = a[e]; a[e] = t;
		int r = 0;
		for (;;) {
			int c = 2 * r + 1; if (c >= e) break;
			if (c + 1 < e && a[c + 1].val > a[c].val) c++;
			if (a[r].val >= a[c].val) break;
			struct sortIdx tt = a[r]; a[r] = a[c]; a[c] = tt; r = c;
		}
	}
}

staticx int nifti_fillh(nifti_image *nim, int is26) {
	if (nim->nvox < 1)
		return 1;
	if (nim->datatype != DT_CALC)
		return 1;
	size_t nvox3DSize;
	if (nii_mul_size((size_t)nim->nx, (size_t)nim->ny, &nvox3DSize) ||
			nii_mul_size(nvox3DSize, (size_t)nim->nz, &nvox3DSize) ||
			nvox3DSize < 1 || nvox3DSize > INT_MAX ||
			(nim->nvox % nvox3DSize) != 0 ||
			(nim->nvox / nvox3DSize) > INT_MAX)
		return 1;
	int nvox3D = (int)nvox3DSize;
	int nvol = nim->nvox / nvox3D;
	uint8_t *vx = (uint8_t *)malloc(nim->nvox);
	if (!vx) {
		printfx("fillh failed to allocate memory\n");
		return 1;
	}
	memset(vx, 0, nim->nvox * sizeof(uint8_t));
	size_t n1 = 0;
	flt *f32 = (flt *)nim->data;
	for (size_t i = 0; i < nim->nvox; i++)
		if (f32[i] > 0.0) {
			n1++;
			vx[i] = 1;
		}
	if ((n1 < 1) || (nim->nx < 3) || (nim->ny < 3) || (nim->nz < 3)) {
		// if fewer than 3 rows, columns or slices all voxels touch edge.
		// only a binary threshold, not a flood fill
		for (size_t i = 0; i < nim->nvox; i++)
			f32[i] = vx[i];
		free(vx);
		return 1;
	}
	// set up kernel to search for neighbors.
	int numk = 6;
	if (is26)
		numk = 26;
	int32_t k[26];
	if (is26) {
		int j = 0;
		for (int z = -1; z <= 1; z++)
			for (int y = -1; y <= 1; y++)
				for (int x = -1; x <= 1; x++) {
					if ((x == 0) && (y == 0) && (z == 0))
						continue;
					k[j] = x + (y * nim->nx) + (z * nim->nx * nim->ny);
					j++;
				} // for x
	} else {					  // if 26 neighbors else 6..
		k[0] = nim->nx * nim->ny; // up
		k[1] = -k[0];			  // down
		k[2] = nim->nx;			  // anterior
		k[3] = -k[2];			  // posterior
		k[4] = 1;				  // left
		k[5] = -1;
	}
// https://en.wikipedia.org/wiki/Flood_fill
	int oom = 0;
	#pragma omp parallel for reduction(| : oom)
	for (int v = 0; v < nvol; v++) {
		uint8_t *vxv = vx;
		vxv += (v * nvox3D);
		uint8_t *vxs = (uint8_t *)malloc(nvox3DSize);
		int32_t *q = (int32_t *)malloc(nvox3DSize * sizeof(int32_t)); // queue with untested seed
		if (!vxs || !q) {
			free(vxs);
			free(q);
			oom = 1;
			continue;
		}
		xmemcpy(vxs, vxv, nvox3D * sizeof(uint8_t));					  // dst, src
		int qlo = 0;
		int qhi = -1; // ints always signed in C!
		// load edges
		size_t i = 0;
		for (int z = 0; z < nim->nz; z++) {
			int zedge = 0;
			if ((z == 0) || (z == (nim->nz - 1)))
				zedge = 1;
			for (int y = 0; y < nim->ny; y++) {
				int yedge = 0;
				if ((y == 0) || (y == (nim->ny - 1)))
					yedge = 1;
				for (int x = 0; x < nim->nx; x++) {
					if ((vxs[i] == 0) && (zedge || yedge || (x == 0) || (x == (nim->nx - 1)))) { // found new seed
						vxs[i] = 1;																 // do not find again
						qhi++;
						q[qhi] = i;
					} // new seed
					i++;
				} // for x
			} // y
		} // z
		// printf("seeds %d kernel %d\n", qhi+1, numk);
		// run a 'first in, first out' queue
		while (qhi >= qlo) {
			// retire one seed, add 0..6 new ones (fillh) or 0..26 new ones (fillh26)
			for (int j = 0; j < numk; j++) {
				int jj = q[qlo] + k[j];
				if ((jj < 0) || (jj >= nvox3D))
					continue;
				if (vxs[jj] != 0)
					continue;
				// add new seed;
				vxs[jj] = 1;
				qhi++;
				q[qhi] = jj;
			}
			qlo++;
		} // while qhi >= qlo: continue until all seeds tested
		for (size_t i = 0; i < nvox3D; i++)
			if (vxs[i] == 0)
				vxv[i] = 1; // hidden internal voxel not found from the fill
		free(vxs);
		free(q);
	} // for each volume
	if (oom) {
		free(vx);
		printfx("fillh failed to allocate thread scratch memory\n");
		return 1;
	}
	for (size_t i = 0; i < nim->nvox; i++)
		f32[i] = vx[i];
	free(vx);
	return 0;
}

#ifndef USING_R
staticx void rand_test(void) {
	// https://www.phoronix.com/scan.php?page=news_item&px=Linux-RdRand-Sanity-Check
	int r0 = rand();
	for (int i = 0; i < 7; i++)
		if (rand() != r0)
			return;
	printfx("RDRAND gives funky output: update firmware\n");
}
#endif

staticx int nifti_unary(nifti_image *nim, enum eOp op) {
	if (nim->nvox < 1)
		return 1;
	if (nim->datatype != DT_CALC) {
		printfx("nifti_unary: Unsupported datatype %d\n", nim->datatype);
		return 1;
	}
	flt *f32 = (flt *)nim->data;
	if (op == exp1) {
		for (size_t i = 0; i < nim->nvox; i++)
			f32[i] = exp(f32[i]);
	} else if (op == log1) {
		for (size_t i = 0; i < nim->nvox; i++) {
			if (f32[i] <= 0.0)
				f32[i] = 0.0;
			else
				f32[i] = log(f32[i]);
		}
	} else if (op == floor1) {
		for (size_t i = 0; i < nim->nvox; i++)
			f32[i] = floor(f32[i]);
	} else if (op == round1) {
		for (size_t i = 0; i < nim->nvox; i++)
			f32[i] = round(f32[i]);
	} else if (op == ceil1) {
		for (size_t i = 0; i < nim->nvox; i++)
			f32[i] = ceil(f32[i]);
	} else if (op == trunc1) {
		for (size_t i = 0; i < nim->nvox; i++)
			f32[i] = trunc(f32[i]);
	} else if (op == sin1) {
		for (size_t i = 0; i < nim->nvox; i++)
			f32[i] = sin(f32[i]);
	} else if (op == cos1) {
		for (size_t i = 0; i < nim->nvox; i++)
			f32[i] = cos(f32[i]);
	} else if (op == tan1) {
		for (size_t i = 0; i < nim->nvox; i++)
			f32[i] = tan(f32[i]);
	} else if (op == asin1) {
		for (size_t i = 0; i < nim->nvox; i++)
			f32[i] = asin(f32[i]);
	} else if (op == acos1) {
		for (size_t i = 0; i < nim->nvox; i++)
			f32[i] = acos(f32[i]);
	} else if (op == atan1) {
		for (size_t i = 0; i < nim->nvox; i++)
			f32[i] = atan(f32[i]);
	} else if (op == sqr1) {
		for (size_t i = 0; i < nim->nvox; i++)
			f32[i] = f32[i] * f32[i]; //<- pow(a,x) uses flt for x
	} else if (op == sqrt1) {
		nifti_sqrt(f32, nim->nvox);
	} else if (op == recip1) { // https://stackoverflow.com/questions/10606483/sse-reciprocal-if-not-zero
		for (size_t i = 0; i < nim->nvox; i++) {
			if (f32[i] == 0.0f)
				continue;
			f32[i] = 1.0 / f32[i];
		}
	} else if (op == abs1) {
		for (size_t i = 0; i < nim->nvox; i++)
			f32[i] = fabs(f32[i]);
	} else if (op == bin1) {
		for (size_t i = 0; i < nim->nvox; i++) {
			if (f32[i] > 0)
				f32[i] = 1.0f;
			else
				f32[i] = 0.0f;
		}
	} else if (op == binv1) {
		for (size_t i = 0; i < nim->nvox; i++) {
			if (f32[i] > 0)
				f32[i] = 0.0f;
			else
				f32[i] = 1.0f;
		}
	} else if (op == edge1) {
		if ((nim->dx == 0.0) || (nim->dy == 0.0) || (nim->dz == 0.0)) {
			printfx("edge requires non-zero pixdim1/pixdim2/pixdim3\n");
			return 1;
		}
#define fltx double
		fltx xscl = 1.0 / (sqr(nim->dx));
		fltx yscl = 1.0 / (sqr(nim->dy));
		fltx zscl = 1.0 / (sqr(nim->dz));
		fltx xyzscl = 1.0 / (2.0 * sqrt(xscl + yscl + zscl));
		if (nim->nz < 2) {					// no slices 'above' or 'below' for 2D
			size_t nxy = nim->nx * nim->ny; // slice increment
			int nvol = nim->nvox / nxy;
			if ((nvol * nxy) != nim->nvox)
				return 1;
			int oom = 0;
#pragma omp parallel for reduction(|:oom)
			for (int v = 0; v < nvol; v++) { // find maximum for each entire volume (excepted observed volume 0)
				flt *inp = (flt *)malloc(nxy * sizeof(flt));
				if (!inp) {
					oom = 1;
					continue;
				}
				flt *o32 = (flt *)f32;
				o32 += v * nxy;
				xmemcpy(inp, o32, nxy * sizeof(flt)); // dst, src
				for (int y = 1; (y < (nim->ny - 1)); y++) {
					size_t yo = y * nim->nx;
					for (int x = 1; (x < (nim->nx - 1)); x++) {
						size_t vx = yo + x;
						fltx xv = sqr(inp[vx + 1] - inp[vx - 1]) * xscl;
						fltx yv = sqr(inp[vx + nim->nx] - inp[vx - nim->nx]) * yscl;
						o32[vx] = sqrt(xv + yv) * xyzscl;
					} // x
				} // y
				free(inp);
			} // for v
			return oom ? 1 : 0;
		} // edge for 2D volume(s)
		int nvox3D = nim->nx * nim->ny * nim->nz;
		int nvol = nim->nvox / nvox3D;
		if ((nvox3D * nvol) != nim->nvox)
			return 1;
		size_t nxy = nim->nx * nim->ny; // slice increment
		int oom = 0;
#pragma omp parallel for reduction(|:oom)
		for (int v = 0; v < nvol; v++) { // find maximum for each entire volume (excepted observed volume 0)
			flt *inp = (flt *)malloc(nvox3D * sizeof(flt));
			if (!inp) {
				oom = 1;
				continue;
			}
			flt *o32 = (flt *)f32;
			o32 += v * nvox3D;
			xmemcpy(inp, o32, nvox3D * sizeof(flt)); // dst, src
			for (int z = 1; (z < (nim->nz - 1)); z++) {
				size_t zo = z * nxy;
				for (int y = 1; (y < (nim->ny - 1)); y++) {
					size_t yo = y * nim->nx;
					for (int x = 1; (x < (nim->nx - 1)); x++) {
						size_t vx = zo + yo + x;
						fltx xv = sqr(inp[vx + 1] - inp[vx - 1]) * xscl;
						fltx yv = sqr(inp[vx + nim->nx] - inp[vx - nim->nx]) * yscl;
						fltx zv = sqr(inp[vx + nxy] - inp[vx - nxy]) * zscl;
						o32[vx] = sqrt(xv + yv + zv) * xyzscl;
					} // x
				} // y
			} // z
			free(inp);
		} // for v
		return oom ? 1 : 0; // edge for 3D volume(s)
	} else if (op == index1) {
		// nb FSLmaths flips dim[1] depending on determinant
		size_t idx = 0;
		if (!neg_determ(nim)) { // flip x
			size_t nyzt = nim->nvox / nim->nx;
			if ((nyzt * nim->nx) != nim->nvox)
				return 1;
			for (size_t i = 0; i < nyzt; i++) {
				size_t row = i * nim->nx;
				;
				int x = nim->nx;
				while (x > 0) {
					x--;
					if (f32[row + x] != 0)
						f32[row + x] = idx++;
				} // for each column (x)
			} // for each row (yzt)
		} else // don't flip x
			for (size_t i = 0; i < nim->nvox; i++)
				if (f32[i] != 0)
					f32[i] = idx++;
	} else if (op == nan1) {
		for (size_t i = 0; i < nim->nvox; i++)
			if (isnanx(f32[i]))
				f32[i] = 0.0;
	} else if (op == nanm1) {
		for (size_t i = 0; i < nim->nvox; i++)
			if (isnanx(f32[i]))
				f32[i] = 1.0;
			else
				f32[i] = 0.0;
	} else if (op == rand1) {
#ifdef USING_R
		for (size_t i = 0; i < nim->nvox; i++)
			f32[i] += (flt)unif_rand();
#else
		rand_test();
		flt scl = (1.0 / RAND_MAX);
		for (size_t i = 0; i < nim->nvox; i++)
			f32[i] += rand() * scl;
#endif
	} else if (op == randn1) {
#ifdef USING_R
		for (size_t i = 0; i < nim->nvox; i++)
			f32[i] += (flt)norm_rand();
#else
		rand_test();
		// https://en.wikipedia.org/wiki/Box–Muller_transform
		// for SIMD see https://github.com/miloyip/normaldist-benchmark
		static const flt sigma = 1.0f;
		static const flt mu = 0.0;
		// static const flt epsilon = FLT_EPSILON;
		static const flt two_pi = 2.0 * 3.14159265358979323846;
		static const flt scl = (1.0 / RAND_MAX);
		// fill pairs
		for (size_t i = 0; i < (nim->nvox - 1); i += 2) {
			flt u1, u2;
			do {
				u1 = rand() * scl;
				u2 = rand() * scl;
			} while (u1 <= epsilon);
			flt su1 = sqrt(-2.0 * log(u1));
			flt z0 = su1 * cos(two_pi * u2);
			flt z1 = su1 * sin(two_pi * u2);
			f32[i] += z0 * sigma + mu;
			f32[i + 1] += z1 * sigma + mu;
		}
		// if odd, fill final voxel
		if (nim->nvox % 2 != 0) {
			flt u1, u2;
			do {
				u1 = rand() * scl;
				u2 = rand() * scl;
			} while (u1 <= epsilon);
			flt z0 = sqrt(-2.0 * log(u1)) * cos(two_pi * u2);
			f32[nim->nvox - 1] += z0 * sigma + mu;
		}
#endif
	} else if (op == range1) {
		flt mn = f32[0];
		flt mx = mn;
		for (size_t i = 0; i < nim->nvox; i++) {
			mn = fmin(f32[i], mn);
			mx = fmax(f32[i], mx);
		}
		nim->cal_min = mn;
		nim->cal_max = mx;
	} else if (op == rank1) {
		int nvox3D = nim->nx * nim->ny * nim->nz;
		int nvol = nim->nvox / nvox3D;
		if ((nvox3D * nvol) != nim->nvox)
			return 1;
		if (nvol <= 1) {
			// you are always first if you are the only one to show up...
			for (size_t i = 0; i < nim->nvox; i++)
				f32[i] = 1;
		} else {
			int oom = 0;
#pragma omp parallel for reduction(| : oom)
			for (int i = 0; i < nvox3D; i++) {
				// how do we handle ties?
				struct sortIdx *k = (struct sortIdx *)malloc((size_t)nvol * sizeof(struct sortIdx));
				if (!k) { // was dereferenced unchecked on the next line
					oom = 1;
					continue;
				}
				size_t j = i;
				for (int v = 0; v < nvol; v++) {
					k[v].val = f32[j];
					k[v].idx = j;
					j += nvox3D;
				}
				int varies = 0;
				for (int v = 0; v < nvol; v++) {
					if (k[v].val != k[0].val) {
						varies = 1;
						break;
					}
				}
				if (varies) {
					heapsort_sortIdx(k, nvol); // was qsort+comparator (WASM call_indirect)
					for (int v = 0; v < nvol; v++)
						f32[k[v].idx] = v + 1;
				} else {
					j = i;
					for (int v = 0; v < nvol; v++) {
						f32[j] = v + 1;
						j += nvox3D;
					}
				}
				free(k);
			} // for i
			if (oom) {
				printfx("rank failed to allocate thread scratch memory\n");
				return 1;
			}
		} // nvol > 1
	} else if (op == ranknorm1) {
		int nvox3D = nim->nx * nim->ny * nim->nz;
		int nvol = nim->nvox / nvox3D;
		if ((nvox3D * nvol) != nim->nvox)
			return 1;
		if (nvol <= 1) {
			// you are always first if you are the only one to show up...
			const flt kNaN = NAN;
			for (int i = 0; i < nim->nvox; i++)
				f32[i] = kNaN;
		} else {
			int oom = 0;
#pragma omp parallel for reduction(| : oom)
			for (int i = 0; i < nvox3D; i++) {
				struct sortIdx *k = (struct sortIdx *)malloc((size_t)nvol * sizeof(struct sortIdx));
				if (!k) { // was dereferenced unchecked on the next line
					oom = 1;
					continue;
				}
				size_t j = i;
				double sum = 0.0;
				for (int v = 0; v < nvol; v++) {
					k[v].val = f32[j];
					sum += k[v].val;
					k[v].idx = j;
					j += nvox3D;
				}
				double mean = sum / nvol;
				double sumSqr = 0.0;
				for (int v = 0; v < nvol; v++)
					sumSqr += sqr(k[v].val - mean);
				double stdev = sqrt(sumSqr / (nvol - 1));

				heapsort_sortIdx(k, nvol); // was qsort+comparator (WASM call_indirect)
				// strange formula, but replicates fslmaths, consider nvol=3 rank[2,0,1] will be pval [2.5/3, 1.5/3, 0.5/3]
				for (int v = 0; v < nvol; v++)
					f32[k[v].idx] = (stdev * -qginv((double)(v + 0.5) / (double)nvol)) + mean;
				free(k);
			} // for i
			if (oom) {
				printfx("ranknorm failed to allocate thread scratch memory\n");
				return 1;
			}
		} // nvol > 1
	} else if (op == ztop1) {
#ifdef DT32 // issue8
		flt mn = -5.419;
#else
		flt mn = -8.2923;
#endif
		flt mx = 8.2923;
		size_t nClamp = 0;
		for (size_t i = 0; i < nim->nvox; i++) {
			if (f32[i] < mn) {
				nClamp++;
				f32[i] = 1.0; // ptoz = infinity
			} else if (f32[i] > mx) {
				nClamp++;
				f32[i] = 0.0; // ptoz = -infinity
			} else
				f32[i] = qg(MAX(f32[i], mn));
		}
		if (nClamp > 0)
			printfx("ztop clamped %zu extreme z-scores\n", nClamp);
	} else if (op == ztopc1) {
#ifdef DT32 // issue8
		flt mn = -5.41;
#else
		flt mn = -8.29;
#endif
		flt mx = 13.0;
		size_t nClamp = 0;
		for (size_t i = 0; i < nim->nvox; i++) {
			if ((f32[i] < mn) || (f32[i] >= mx))
				nClamp++;
			f32[i] = qg(MAX(f32[i], mn));
		}
		if (nClamp > 0)
			printfx("ztop clamped %zu extreme z-scores\n", nClamp);
	} else if (op == ptoz1) {
		// given p, return x such that Q(x)=p, for 0 < p < 1
		//  #ifdef DT32
		const flt kNaN = NAN;
		// const flt kNaN = 0.0 / 0.0;
		for (size_t i = 0; i < nim->nvox; i++) {
			if (isnanx(f32[i]))
				f32[i] = kNaN;
			if ((f32[i] <= 0.0) || (f32[i] >= 1.0)) // for fslmaths compatibility
				f32[i] = 0;
			else
				f32[i] = qginv(f32[i]);
		}
	} else if (op == ptozc1) {
		// given p, return x such that Q(x)=p, for 0 < p < 1
		//  #ifdef DT32
		const flt kNaN = NAN;
		// const flt kNaN = 0.0 / 0.0;
		size_t nClamp = 0;
		for (size_t i = 0; i < nim->nvox; i++) {
			if ((f32[i] <= 0.0) || (f32[i] >= 1.0))
				nClamp++;
			if ((f32[i] < 0.0) || (f32[i] > 1.0))
				f32[i] = kNaN;
			else
				f32[i] = qginv(f32[i]);
		}
		if (nClamp > 0)
			printfx("ztop clamped %zu extreme z-scores\n", nClamp);
	} else if ((op == pval1) || (op == pval01)) {
		int nvox3D = nim->nx * nim->ny * nim->nz;
		int nvol = nim->nvox / nvox3D;
		if ((nvox3D * nvol) != nim->nvox)
			return 1;
		if (nvol <= 1) {
			printfx("permutation tests require 4D datasets.\n");
			return 1;
		}
		flt *o32 = (flt *)nii_calloc((size_t)nvox3D, sizeof(flt)); // becomes nim->data
		if (o32 == NULL) {
			printfx("pval failed to allocate memory\n");
			return 1;
		}
#pragma omp parallel for
		for (int i = 0; i < nvox3D; i++) {
			size_t vi = i;
			flt obs = f32[vi]; // observed value - see if it is extreme relative to permutations
			int nNotZero = 0;
			int nGreater = 0;
			int nEqual = 0; // observation in first volume
			flt f32v0 = f32[vi];
			for (int v = 0; v < nvol; v++) {
				if (f32[vi] != 0)
					nNotZero++;
				if (f32[vi] == f32v0)
					nEqual++;
				if (f32[vi] >= obs)
					nGreater++;
				vi += nvox3D;
			}
			if (op == pval1) {
				// if (nEqual == nvol)
				//	o32[i] = 0.0;
				// else
				o32[i] = (double)nGreater / (double)nvol;
			} else {
				if (nEqual == nvol)
					o32[i] = 0.0;
				else if (obs == 0)
					o32[i] = 1.0;
				else // nZero must be at least 1: the observed data is not zero
					o32[i] = (double)nGreater / (double)(nNotZero);
			}
		} // for i
		nim->nvox = nvox3D;
		nim->ndim = 3;
		nim->nt = 1;
		// nim->dim[0] = 3;
		// nim->dim[4] = 1;
		free(nim->data);
		nim->data = (void *)o32;
	} else if (op == cpval1) {
		int nvox3D = nim->nx * nim->ny * nim->nz;
		int nvol = nim->nvox / nvox3D;
		if ((nvox3D * nvol) != nim->nvox)
			return 1;
		if (nvol <= 1) {
			printfx("permutation tests require 4D datasets.\n");
			return 1;
		}
		flt *o32 = (flt *)nii_calloc((size_t)nvox3D, sizeof(flt)); // becomes nim->data
		flt *vmax = (flt *)malloc((size_t)nvol * sizeof(flt));   // scratch, free'd below
		if (o32 == NULL || vmax == NULL) {
			free(o32);
			free(vmax);
			printfx("cpval failed to allocate memory\n");
			return 1;
		}
#pragma omp parallel for
		for (int v = 1; v < nvol; v++) { // find maximum for each entire volume (excepted observed volume 0)
			size_t vo = v * nvox3D;
			flt mx = f32[vo];
			for (int i = 0; i < nvox3D; i++)
				mx = MAX(mx, f32[vo + i]);
			vmax[v] = mx;
			// printf("%d %g\n", v, mx);
		}
#pragma omp parallel for
		for (int i = 0; i < nvox3D; i++) {
			flt obs = f32[i]; // observed value - see if it is extreme relative to permutations
			int nGreater = 1; // count observation
			for (int v = 1; v < nvol; v++)
				if (vmax[v] >= obs)
					nGreater++;
			o32[i] = (double)nGreater / (double)nvol;
		} // for i
		free(vmax);
		nim->nvox = nvox3D;
		nim->ndim = 3;
		nim->nt = 1;
		// nim->dim[0] = 3;
		// nim->dim[4] = 1;
		free(nim->data);
		nim->data = (void *)o32;
	} else {
		printfx("nifti_unary: Unsupported operation\n");
		return 1;
	}
	return 0;
} // nifti_unary()

staticx int nifti_thrp(nifti_image *nim, double v, enum eOp op) {
	// -thrp: use following percentage (0-100) of ROBUST RANGE to threshold current image (zero anything below the number)
	// -thrP: use following percentage (0-100) of ROBUST RANGE of positive voxels and threshold below
	// -uthrp : use following percentage (0-100) of ROBUST RANGE to upper-threshold current image (zero anything above the number)
	// -uthrP : use following percentage (0-100) of ROBUST RANGE of positive voxels and threshold above
	if ((v < 0.0) || (v > 100.0)) {
		printfx("nifti_thrp: threshold should be between 0..100\n");
		return 1;
	}
	flt pct2, pct98;
	int positiveOnly = 0;
	if ((op == thrP) || (op == uthrP))
		positiveOnly = 1;
	if (nifti_robust_range(nim, &pct2, &pct98, positiveOnly) != 0)
		return 1;
	flt thresh = pct2 + ((v / 100.0) * (pct98 - pct2));
	int modifyBrightVoxels = 0;
	flt newIntensity = 0.0;
	if ((op == clamp) || (op == uclamp))
		newIntensity = thresh;
	if ((op == uthrp) || (op == uthrP) || (op == uclamp))
		modifyBrightVoxels = 1;
	nifti_thr(nim, thresh, modifyBrightVoxels, newIntensity);
	return 0;
} // nifti_thrp()

staticx int nifti_roc(nifti_image *nim, double fpThresh, const char *foutfile, const char *fnoise, const char *ftruth) {
	if (nim->datatype != DT_CALC)
		return 1;
	//(nim, thresh, argv[outfile], fnoise, argv[truth]);
	// fslmaths appears to ignore voxels on edge of image, and will crash with small images:
	// error: sort(): given object has non-finite elements
	// therefore, there is a margin ("border") around the volume
	int border = 5;					  // in voxels
	int mindim = border + border + 1; // e.g. minimum size has one voxel surrounded by border on each side
	if ((nim->nx < mindim) || (nim->ny < mindim) || (nim->nz < mindim)) {
		printfx("volume too small for ROC analyses\n");
		return 1;
	}
	if (nim->nvox > (nim->nx * nim->ny * nim->nz)) {
		printfx("ROC input should be 3D image (not 4D)\n"); // fslmaths seg faults
		return 1;
	}
	if ((fpThresh <= 0.0) || (fpThresh >= 1.0)) {
		printfx("ROC false-positive threshold should be between 0 and 1, not '%g'\n", fpThresh);
		return 1;
	}
	if (nii_admit_file_before_load(ftruth, "-roc", 1))
		return 2;
	nifti_image *nimTrue = nifti_image_read2(ftruth, 1);
	if (!nimTrue) {
		printfx("** failed to read NIfTI image from '%s'\n", ftruth);
		return 2;
	}
	if (nii_admit_image_for_op(nimTrue, "-roc", 1, ftruth)) {
		nifti_image_free(nimTrue);
		return 2;
	}
	if ((nim->nx != nimTrue->nx) || (nim->ny != nimTrue->ny) || (nim->nz != nimTrue->nz)) {
		printfx("** Truth image is the wrong size %" PRId64 "x%" PRId64 "x%" PRId64 " vs %" PRId64 "x%" PRId64 "x%" PRId64 "\n", nim->nx, nim->ny, nim->nz, nimTrue->nx, nimTrue->ny, nimTrue->nz);
		nifti_image_free(nimTrue);
		return 1;
	}
	int truthNvox3D = 0;
	if (nii_nvox3d_int(nimTrue, &truthNvox3D) || nimTrue->nvox != truthNvox3D) {
		printfx("ROC truth should be 3D image (not 4D)\n"); // fslmaths seg faults
		nifti_image_free(nimTrue); // was a leak on this reject
		return 1;
	}
	/* Convert the truth image to the calculation type with ITS OWN input header. Without this a
	   uint8/int16 truth (the normal case) was reinterpreted byte-for-byte as float32 — an
	   out-of-bounds/garbage read; '-dt double' likewise misread a float32 truth. */
	in_hdr thdr = set_input_hdr(nimTrue);
	if (nifti_image_change_datatype(nimTrue, nim->datatype, &thdr) != 0) {
		printfx("** failed to convert ROC truth image\n");
		nifti_image_free(nimTrue);
		return 1;
	}
	nifti_image *nimNoise = NULL;
	// count number of tests
	// If the truth image contains negative voxels these get excluded from all calculations
	int nTest = 0;
	int nTrue = 0;
	size_t i = 0;
	flt *imgTrue = (flt *)nimTrue->data;
	flt *imgObs = (flt *)nim->data;
	for (int z = 0; z < nim->nz; z++)
		for (int y = 0; y < nim->ny; y++)
			for (int x = 0; x < nim->nx; x++) {
				if ((imgTrue[i] >= 0) && (x >= border) && (y >= border) && (z >= border) && (x < (nim->nx - border)) && (y < (nim->ny - border)) && (z < (nim->nz - border))) {
					nTest++;
					if (imgTrue[i] > 0)
						nTrue++;
				}
				i++;
			}
	if (nTest < 1) {
		printfx("** All truth voxels inside border are negative\n");
		nifti_image_free(nimTrue);
		return 1;
	}
	// printf("%d %d = %d\n", nTrue, nFalse, nTest);
	if (nTest == nTrue)
		printfx("Warning: All truth voxels inside border are the same (all true or all false)\n");
	if ((nTrue < 1) || (nTrue >= nTest)) { // tp/nTrue and fp/nFalse divisors must be positive
		printfx("** ROC needs both positive and negative truth voxels inside the border (nTrue=%d, nTest=%d)\n", nTrue, nTest);
		nifti_image_free(nimTrue);
		return 1;
	}
	struct sortIdx *k = (struct sortIdx *)malloc(nTest * sizeof(struct sortIdx));
	if (!k) {
		printfx("ROC failed to allocate sort workspace\n");
		nifti_image_free(nimTrue);
		return 1;
	}
	// load the data
	nTest = 0;
	i = 0;
	for (int z = 0; z < nim->nz; z++)
		for (int y = 0; y < nim->ny; y++)
			for (int x = 0; x < nim->nx; x++) {
				if ((imgTrue[i] >= 0) && (x >= border) && (y >= border) && (z >= border) && (x < (nim->nx - border)) && (y < (nim->ny - border)) && (z < (nim->nz - border))) {
					k[nTest].val = imgObs[i];
					k[nTest].idx = imgTrue[i] > 0;
					nTest++;
				}
				i++;
			}
	heapsort_sortIdx(k, nTest); // was qsort+comparator (WASM call_indirect)
	// for (int v = 0; v < nvol; v++ )
	//	f32[ k[v].idx ] = v + 1;
	// printf("%d tests, intensity range %g..%g\n", nTest, k[0].val, k[nTest-1].val);
	FILE *txt = fopen(foutfile, "w+");
	if (!txt) {
		printfx("ROC failed to open output '%s'\n", foutfile);
		free(k);
		nifti_image_free(nimTrue);
		return 1;
	}
	flt threshold = k[nTest - 1].val;		  // maximum observed intensity
	int bins = 1000;						  // step size: how often are results reported
	flt step = (threshold - k[0].val) / bins; //[max-min]/bins
	int fp = 0;
	int tp = 0;
	if (fnoise != NULL) {
		if (nii_admit_file_before_load(fnoise, "-roc", 1)) {
			fclose(txt);
			free(k);
			nifti_image_free(nimTrue);
			return 2;
		}
		nimNoise = nifti_image_read2(fnoise, 1);
		if (!nimNoise) {
			printfx("** failed to read NIfTI image from '%s'\n", fnoise);
			fclose(txt);
			free(k);
			nifti_image_free(nimTrue);
			return 1;
		}
		if (nii_admit_image_for_op(nimNoise, "-roc", 1, fnoise)) {
			fclose(txt);
			free(k);
			nifti_image_free(nimTrue);
			nifti_image_free(nimNoise);
			return 2;
		}
		if ((nim->nx != nimNoise->nx) || (nim->ny != nimNoise->ny) || (nim->nz != nimNoise->nz)) {
			printfx("** Noise image is the wrong size %" PRId64 "x%" PRId64 "x%" PRId64 " vs %" PRId64 "x%" PRId64 "x%" PRId64 "\n", nim->nx, nim->ny, nim->nz, nimNoise->nx, nimNoise->ny, nimNoise->nz);
			fclose(txt);
			free(k);
			nifti_image_free(nimTrue);
			nifti_image_free(nimNoise);
			return 1;
		}
		/* ROC retains int-sized volume counts and offsets. Reject an oversized/malformed auxiliary
		   stack once at its load boundary; the current-image huge gate cannot see this operand. */
		int nvox3D = 0;
		if (nii_nvox3d_int(nimNoise, &nvox3D) || nimNoise->nvox > INT_MAX) {
			printfx("** ROC noise image exceeds the supported INT_MAX stack size\n");
			fclose(txt);
			free(k);
			nifti_image_free(nimTrue);
			nifti_image_free(nimNoise);
			return 1;
		}
		in_hdr nhdr = set_input_hdr(nimNoise); // same datatype hazard as the truth image
		if (nifti_image_change_datatype(nimNoise, nim->datatype, &nhdr) != 0) {
			printfx("** failed to convert ROC noise image\n");
			fclose(txt);
			free(k);
			nifti_image_free(nimTrue);
			nifti_image_free(nimNoise);
			return 1;
		}
		//Matlab script roc.m generates samples you can process with fslmaths.\
		// The fslmaths text file includes two additional columns of output not described by the help documentation
		// Appears to find maximum signal in each noise volume, regardless of whether it is a hit or false alarm.
		if ((nvox3D < 1) || (nimNoise->nvox % nvox3D != 0) || (nimNoise->nvox / nvox3D < 1)) {
			printfx("** ROC noise image must be an integral stack of same-size volumes\n");
			fclose(txt);
			free(k);
			nifti_image_free(nimTrue);
			nifti_image_free(nimNoise);
			return 1;
		}
		int nvol = nimNoise->nvox / nvox3D;
		if (nvol < 10)
			printfx("Warning: Noise images should include many volumes for estimating familywise error/\n");
		flt *imgNoise = (flt *)nimNoise->data;
		flt *mxVox = (flt *)malloc(nvol * sizeof(flt));
		if (!mxVox) {
			printfx("ROC failed to allocate noise workspace\n");
			nifti_image_free(nimNoise);
			fclose(txt);
			free(k);
			nifti_image_free(nimTrue);
			return 1;
		}
		for (int v = 0; v < nvol; v++) { // for each volume
			mxVox[v] = -INFINITY;
			size_t vo = (size_t)v * (size_t)nvox3D;
			size_t vi = 0;
			for (int z = 0; z < nim->nz; z++)
				for (int y = 0; y < nim->ny; y++)
					for (int x = 0; x < nim->nx; x++) {
						if ((imgTrue[vi] >= 0) && (x >= border) && (y >= border) && (z >= border) && (x < (nim->nx - border)) && (y < (nim->ny - border)) && (z < (nim->nz - border)))
							mxVox[v] = MAX(mxVox[v], imgNoise[vo + vi]);
						vi++;
					}
		} // for each volume
		nifti_image_free(nimNoise);
		isort_flt(mxVox, nvol); // small (#volumes); was qsort+comparator
		int idx = nTest - 1;
		flt mxNoise = mxVox[nvol - 1];
		while ((idx >= 1) && (k[idx].val > mxNoise)) {
			tp++;
			idx--;
			if ((idx >= 1) && (k[idx].val != k[idx - 1].val) && (k[idx].val <= threshold)) { // idx-1 guard: no k[-1]
				fprintf(txt, "%g %g %g\n", (double)fp / (double)nvol, (double)tp / (double)nTrue, threshold);
				threshold = threshold - step; // delay next report
			}
		} // more significant than any noise...
		int fpThreshInt = round(fpThresh * nvol); // stop when number of false positives exceed this
		for (int i = nvol - 1; i >= 1; i--) {
			fp++; // false alarm
			while ((idx >= 1) && (k[idx].val >= mxVox[i])) {
				tp++;
				idx--;
				if ((idx >= 1) && (k[idx].val != k[idx - 1].val) && (k[idx].val <= threshold)) { // idx-1 guard: no k[-1]
					fprintf(txt, "%g %g %g\n", (double)fp / (double)nvol, (double)tp / (double)nTrue, threshold);
					threshold = threshold - step; // delay next report
				}
			} // at least as significant as current noise
			/* `i` indexes sorted NOISE maxima; `k` is indexed by the observed-rank cursor `idx`.
			   The former code used k[i], reading out of bounds whenever nvol > nTest. */
			int atObservedBoundary = (idx >= 1) && (k[idx].val != k[idx - 1].val) &&
			                         (k[idx].val <= threshold);
			if ((fp > fpThreshInt) || atObservedBoundary) {
				// printf("%g %g %g\n", (double)fp/(double)nFalse, (double)tp/(double)nTrue, threshold);
				fprintf(txt, "%g %g %g\n", (double)fp / (double)nvol, (double)tp / (double)nTrue, threshold);
				threshold = threshold - step; // delay next report
			}
			if (fp > fpThreshInt)
				break;
		} // inspect all tests...
		free(mxVox);
		// (was exit(1) here — that terminated the process with a failure code AFTER writing the
		// ROC file, leaking txt/k/nimTrue. Fall through to the shared success cleanup below.)
	} else { // if noise image else infer FP/TP from input image
		int nFalse = nTest - nTrue;
		int fpThreshInt = ceil(fpThresh * nFalse); // stop when number of false positives exceed this

		for (int i = nTest - 1; i >= 1; i--) {
			if (k[i].idx == 0)
				fp++; // false alarm
			else
				tp++; // hit
			if ((fp > fpThreshInt) || ((k[i].val != k[i - 1].val) && (k[i].val <= threshold))) {
				// printf("%g %g %g\n", (double)fp/(double)nFalse, (double)tp/(double)nTrue, threshold);
				fprintf(txt, "%g %g %g\n", (double)fp / (double)nFalse, (double)tp / (double)nTrue, threshold);
				threshold = threshold - step; // delay next report
			}
			if (fp > fpThreshInt)
				break;
		} // inspect all tests...
	} // if noise else...
	// Propagate a failed write (e.g. a full filesystem): a truncated ROC report must not exit 0.
	int write_err = ferror(txt);
	if (fclose(txt) != 0)
		write_err = 1;
	free(k);
	nifti_image_free(nimTrue);
	if (write_err) {
		printfx("** failed to write ROC report '%s'\n", foutfile);
		return 1;
	}
	return 0;
}

staticx int nifti_binary(nifti_image *nim, char *fin, enum eOp op) {
	if (nim->nvox < 1)
		return 1;
	if (nim->datatype != DT_CALC) {
		printfx("nifti_binary: Unsupported datatype %d\n", nim->datatype);
		return 1;
	}
	nifti_image *nim2 = nifti_image_read2(fin, 1);
	if (!nim2) {
		printfx("** failed to read NIfTI image from '%s'\n", fin);
		return 2;
	}
	/* Binary math is huge-safe, but packed RGB/RGBA can cross INT_MAX during conversion. Apply
	   the same effective-count policy used for the primary input before allocating that expansion. */
	if (nii_admit_image_for_op(nim2, "-add", 1, fin)) {
		nifti_image_free(nim2);
		return 2;
	}
	nvox_t nvox3D;
	nvox_t nvox3D_2;
	if (nii_nvox3d(nim, &nvox3D) || nii_nvox3d(nim2, &nvox3D_2) ||
		nvox3D != nvox3D_2) {
		printfx("nifti_binary: invalid or unsupported voxel dimensions\n");
		nifti_image_free(nim2);
		return 1;
	}
	if ((nim->nx != nim2->nx) || (nim->ny != nim2->ny) || (nim->nz != nim2->nz)) {
		printfx("** Attempted to process images of different sizes %" PRId64 "x%" PRId64 "x%" PRId64 " vs %" PRId64 "x%" PRId64 "x%" PRId64 "\n", nim->nx, nim->ny, nim->nz, nim2->nx, nim2->ny, nim2->nz);
		nifti_image_free(nim2);
		return 1;
	}
	float displacement_mm = max_displacement_mm(nim, nim2);
	if (displacement_mm > 0.5) { // fslmaths appears to use mm not voxel difference to determine alignment, threshold ~0.5mm
		printfx("WARNING:: Inconsistent orientations for individual images in pipeline! (%gmm)\n", displacement_mm);
		printfx(" Will use voxel-based orientation which is probably incorrect - *PLEASE CHECK*!\n");
	}
	in_hdr ihdr = set_input_hdr(nim2);
	if (nifti_image_change_datatype(nim2, nim->datatype, &ihdr) != 0) {
		nifti_image_free(nim2);
		return 1;
	}
	if (nii_admit_image_for_op(nim2, "-add", 0, fin)) {
		nifti_image_free(nim2);
		return 2;
	}
	flt *imga = (flt *)nim->data;
	flt *imgb = (flt *)nim2->data;
	nvox_t nvola = (nvox_t)(nim->nvox / nvox3D);
	nvox_t nvolb = (nvox_t)(nim2->nvox / nvox3D);
	int rem0 = 0;
	int swap4D = 0; // if 1: input nim was 3D, but nim2 is 4D: output will be 4D
	if ((nvolb > 1) && (nim->nvox != nim2->nvox) && ((op == uthr) || (op == thr))) {
		//"niimath 3D -uthr 4D out" only uses 1st volume of 4D, only one volume out
		printfx("threshold operation expects 3D mask\n"); // fslmaths makes not modification to image
		if (op == uthr)									  // strictly for fslmaths compatibility - makes no sense
			for (size_t i = 0; i < nim->nvox; i++)
				imga[i] = 0;
		nifti_image_free(nim2);
		return 0;
	} else if (nim->nvox != nim2->nvox) {
		// situation where one input is 3D and the other is 4D
		if ((nvola != 1) && ((nvolb != 1))) {
			printfx("nifti_binary: both images must have the same number of volumes, or one must have a single volume (%lld and %lld)\n", (long long)nvola, (long long)nvolb);
			nifti_image_free(nim2);
			return 1;
		}
		if (nvola == 1) {
			imgb = (flt *)nim->data;
			imga = (flt *)nim2->data;
			swap4D = 1;
			nvolb = (nvox_t)(nim->nvox / nvox3D);
			nvola = (nvox_t)(nim2->nvox / nvox3D);
		}
	} // make it so imga/novla >= imgb/nvolb
	for (nvox_t v = 0; v < nvola; v++) {  //
		nvox_t va = v * nvox3D;		   // start of volume for image A
		nvox_t vb = (v % nvolb) * nvox3D; // start of volume for image B
		if (op == add) {
			for (nvox_t i = 0; i < nvox3D; i++)
				imga[va + i] += imgb[vb + i];
		} else if (op == sub) {
			if (swap4D) {
				for (nvox_t i = 0; i < nvox3D; i++) {
					imga[va + i] = imgb[vb + i] - imga[va + i];
					// printf(">>[%d]/[%d] %g/%g = %g\n",vb+i, va+i, imgb[vb+i], x, imga[va+i]);
				}
			} else {
				for (nvox_t i = 0; i < nvox3D; i++) {
					// printf("[%d]/[%d] %g/%g\n", va+i, vb+i, imga[va+i], imga[vb+i]);
					imga[va + i] = imga[va + i] - imgb[vb + i];
				}
			}
		} else if (op == mul) {
			for (nvox_t i = 0; i < nvox3D; i++)
				imga[va + i] *= imgb[vb + i];
		} else if (op == max) {
			for (nvox_t i = 0; i < nvox3D; i++)
				imga[va + i] = MAX(imga[va + i], imgb[vb + i]);
		} else if (op == min) {
			for (nvox_t i = 0; i < nvox3D; i++)
				imga[va + i] = MIN(imga[va + i], imgb[vb + i]);
		} else if (op == thr) {
			// thr : use following number to threshold current image (zero anything below the number)
			for (nvox_t i = 0; i < nvox3D; i++)
				if (imga[va + i] < imgb[vb + i])
					imga[va + i] = 0;
		} else if (op == uthr) {
			// uthr : use following number to upper-threshold current image (zero anything above the number)
			for (nvox_t i = 0; i < nvox3D; i++)
				if (imga[va + i] > imgb[vb + i])
					imga[va + i] = 0;

		} else if (op == mas) {
			if (swap4D) {
				for (nvox_t i = 0; i < nvox3D; i++) {
					if (imga[va + i] > 0)
						imga[va + i] = imgb[vb + i];
					else
						imga[va + i] = 0;
				}
			} else {
				for (nvox_t i = 0; i < nvox3D; i++)
					if (imgb[vb + i] <= 0)
						imga[va + i] = 0;
			}
		} else if (op == divX) {
			if (swap4D) {
				for (nvox_t i = 0; i < nvox3D; i++) {
					// flt x = imga[va+i];
					if (imga[va + i] != 0.0f)
						imga[va + i] = imgb[vb + i] / imga[va + i];
					// printf(">>[%d]/[%d] %g/%g = %g\n",vb+i, va+i, imgb[vb+i], x, imga[va+i]);
				}
			} else {
				for (nvox_t i = 0; i < nvox3D; i++) {
					// printf("[%d]/[%d] %g/%g\n", va+i, vb+i, imga[va+i], imga[vb+i]);
					if (imgb[vb + i] == 0.0f)
						imga[va + i] = 0.0f;
					else
						imga[va + i] = imga[va + i] / imgb[vb + i];
				}
			}
		} else if (op == mod) { // afni mod function, divide by zero yields 0 (unlike Matlab, see remtest.m)
			// fractional remainder:
			if (swap4D) {
				for (nvox_t i = 0; i < nvox3D; i++) {
					// printf("!>[%d]/[%d] %g/%g = %g\n",vb+i, va+i, imgb[vb+i], imga[va+i], fmod(trunc(imgb[vb+i]), trunc(imga[va+i])) );
					if (imga[va + i] != 0.0f)
						imga[va + i] = fmod(imgb[vb + i], imga[va + i]);
					else {
						rem0 = 1;
						imga[va + i] = 0; // imgb[vb+i];
					}
				}
			} else {
				for (nvox_t i = 0; i < nvox3D; i++) {
					// printf("?>[%d]/[%d] %g/%g = %g : %g\n", va+i, vb+i, imga[va+i], imgb[vb+i], fmod(imga[va+i], imgb[vb+i]), fmod(trunc(imga[va+i]), trunc(imgb[vb+i])) );
					if (imgb[vb + i] != 0.0f)
						// imga[va+i] = round(fmod(imga[va+i], imgb[vb+i]));
						imga[va + i] = fmod(imga[va + i], imgb[vb + i]);
					else {
						rem0 = 1;
						imga[va + i] = 0;
					}
				}
			}
		} else if (op == rem) { // fmod _rem
			// fractional remainder:
			if (swap4D) {
				for (nvox_t i = 0; i < nvox3D; i++) {
					// printf("!>[%d]/[%d] %g/%g = %g\n",vb+i, va+i, imgb[vb+i], imga[va+i], fmod(trunc(imgb[vb+i]), trunc(imga[va+i])) );
					if (trunc(imga[va + i]) != 0.0f)
						imga[va + i] = fmod(trunc(imgb[vb + i]), trunc(imga[va + i]));
					else {
						rem0 = 1;
						imga[va + i] = imgb[vb + i];
					}
				}
			} else {
				for (nvox_t i = 0; i < nvox3D; i++) {
					// printf("?>[%d]/[%d] %g/%g = %g : %g\n", va+i, vb+i, imga[va+i], imgb[vb+i], fmod(imga[va+i], imgb[vb+i]), fmod(trunc(imga[va+i]), trunc(imgb[vb+i])) );
					if (trunc(imgb[vb + i]) != 0.0f)
						// imga[va+i] = round(fmod(imga[va+i], imgb[vb+i]));
						imga[va + i] = fmod(trunc(imga[va + i]), trunc(imgb[vb + i]));
					else
						rem0 = 1;
				}
			}
		} else {
			printfx("nifti_binary: unsupported operation %d\n", op);
			nifti_image_free(nim2);
			return 1;
		}
	}
	if (swap4D) { // if 1: input nim was 3D, but nim2 is 4D: output will be 4D
		nim->nvox = nim2->nvox;
		nim->ndim = nim2->ndim;
		nim->nt = nim2->nt;
		nim->nu = nim2->nu;
		nim->nv = nim2->nv;
		nim->nw = nim2->nw;
		// for (int i = 4; i < 8; i++) {
		// nim->dim[i] = nim2->dim[i];
		// nim->pixdim[i] = nim2->pixdim[i];
		//}
		nim->dt = nim2->dt;
		nim->du = nim2->du;
		nim->dv = nim2->dv;
		nim->dw = nim2->dw;
		free(nim->data);
		nim->data = nim2->data;
		nim2->data = NULL;
	}
	nifti_image_free(nim2);
	if (rem0) {
		// n.b. newer versions of fslmaths nop longer crash
		// printfx("Warning -rem image included zeros (fslmaths exception)\n");
		return 0;
	}
	return 0;
} // nifti_binary()

#ifdef NII2MESH
staticx int nifti_fdr(nifti_image *nim, double qval) {
	if (nim->datatype != DT_FLOAT32) {
		printfx("nifti_fdr: Unsupported datatype %d\n", nim->datatype);
		exit(1);
	}
	if (nim->intent_code != NIFTI_INTENT_PVAL) {
		printfx("nifti_fdr intent_code should be 22 (NIFTI_INTENT_PVAL) not %d\n", nim->intent_code);
	}
#ifdef DT32
	size_t nvox = nim->nx * nim->ny * nim->nz;
	flt *img = (flt *)nim->data;
	float thresh = fdr(img, qval, nvox);
	printfx("nifti_fdr %g %g\n", qval, thresh);
	exit(0);
#else
	printfx("'-dt double' does not support fdr\n");
	exit(1);
#endif
}
#endif

#ifdef HAVE_CONFORM
staticx int nifti_ras(nifti_image *nim) {
#ifdef DT32
	if (nim->datatype != DT_FLOAT32) {
		printfx("ras: Unsupported datatype %d\n", nim->datatype);
		return 1;
	}
	return toRAS(nim);
#else
	printfx("'-dt double' does not support ras\n");
	return 1;
#endif
}

staticx int nifti_conform(nifti_image *nim) {
#ifdef DT32
	if (nim->datatype != DT_FLOAT32) {
		printfx("conform: Unsupported datatype %d\n", nim->datatype);
		return 1;
	}
	return conform(nim);
#else
	printfx("'-dt double' does not support conform\n");
	return 1;
#endif
}

staticx int nifti_comply(nifti_image *nim, const int outDims[3], const float outPixDims[3], float f_high, int isLinear) {
#ifdef DT32
	if (nim->datatype != DT_FLOAT32) {
		printfx("comply: Unsupported datatype %d\n", nim->datatype);
		return 1;
	}
	return comply(nim, outDims, outPixDims, f_high, isLinear);
#else
	printfx("'-dt double' does not support comply\n");
	return 1;
#endif
}

staticx int nifti_reslice(nifti_image *nim, char *fin, int isLinear) {
#ifdef DT32
	if (nim->datatype != DT_FLOAT32) {
		printfx("reslice: Unsupported datatype %d\n", nim->datatype);
		return 1;
	}
	// reslice() uses only the target's dims/pixdim/affine, never its voxels — read the header
	// only so a large target grid never allocates (or decompresses) its payload.
	nifti_image *nim2 = nifti_image_read(fin, 0);
	if (!nim2) {
		printfx("** failed to read NIfTI header from '%s'\n", fin);
		return 2;
	}
	int nvox3D = 0;
	if (nii_nvox3d_int(nim2, &nvox3D) || nim2->nvox != nvox3D) {
		printfx("** reslice target must be an INT_MAX-safe 3D image\n");
		nifti_image_free(nim2);
		return 1;
	}
	int ok = reslice(nim, nim2, isLinear);
	nifti_image_free(nim2);
	return ok;
#else
	printfx("'-dt double' does not support reslice\n");
	return 1;
#endif
}

#ifdef DT32
// Reslice a float32 mask (any grid, any orientation) onto nim with nearest neighbor and
// set every voxel the mask does not cover to nim's minimum intensity. nimMsk is CONSUMED
// (resliced in place); the caller still owns and frees it. Used by -reslice_mask, which reads
// the mask from a file. It is written to serve an in-memory mask too, so it stays general.
staticx int nii_apply_reslice_mask(nifti_image *nim, nifti_image *nimMsk) {
	flt *img = (flt *)nim->data;
	flt mn = INFINITY;
	for (size_t i = 0; i < nim->nvox; i++)
		mn = MIN(mn, img[i]);
	int isLinear = 0;
	int ok = reslice(nimMsk, nim, isLinear);
	if (ok != 0)
		// reslice failed (e.g. a 4D working image — reslice is 3D-only): nimMsk was NOT resampled
		// onto nim's grid, so it still holds only its own (smaller) 3D buffer. Bail before the
		// mask-application loop, which would otherwise read nim->nvox elements past that buffer.
		return ok;
	flt *imgMsk = (flt *)nimMsk->data;
	for (size_t i = 0; i < nim->nvox; i++) {
		if (imgMsk[i] <= 0)
			img[i] = mn;
	}
	return ok;
}
#endif // DT32

staticx int nifti_reslice_mask(nifti_image *nim, char *fin) {
#ifdef DT32
	if (nim->datatype != DT_FLOAT32) {
		printfx("reslice: Unsupported datatype %d\n", nim->datatype);
		return 1;
	}
	if (nii_reject_oversize_aux(fin, "reslice mask")) // header-only: reject a huge mask before load
		return 1;
	nifti_image *nimMsk = nifti_image_read(fin, 1); // nifti_image_read2(fin, 1);
	if (!nimMsk) {
		printfx("** failed to read NIfTI image from '%s'\n", fin);
		return 2;
	}
	int maskNvox3D = 0;
	if (nii_nvox3d_int(nimMsk, &maskNvox3D) || nimMsk->nvox != maskNvox3D) {
		printfx("** reslice mask must be an INT_MAX-safe 3D image\n");
		nifti_image_free(nimMsk);
		return 1;
	}
	in_hdr ihdr = set_input_hdr(nimMsk);
	if (nifti_image_change_datatype(nimMsk, DT_FLOAT32, &ihdr) != 0) {
		nifti_image_free(nimMsk); // was a leak on conversion failure
		return 1;
	}
	int ok = nii_apply_reslice_mask(nim, nimMsk);
	nifti_image_free(nimMsk);
	return ok;
#else
	printfx("'-dt double' does not support reslice\n");
	return 1;
#endif
}

#ifdef HAVE_SKULLSTRIP
// -skullstrip: expand a surface from inside the head until it wraps the brain, then
// return the ORIGINAL intensities inside it (an -orig_vol-style divergence from
// AFNI's default, which rescales). DT32 only, scalar 3D, guarded -- deliberately NOT
// in kHugeSafeOps. skullstrip_run() is fail-atomic, so a failure here leaves nim as
// it was and the op loop reports it.
staticx int nifti_skullstrip(nifti_image *nim, int in_datatype, int fast) {
#ifdef DT32
	int nvox3D = 0;
	if (nii_nvox3d_int(nim, &nvox3D) || nim->nvox != (size_t)nvox3D) {
		printfx("skullstrip: requires a scalar 3D image (not 4D, not oversized)\n");
		return 1;
	}
	return skullstrip_run(nim, in_datatype, fast);
#else
	(void)nim; (void)in_datatype; (void)fast;
	printfx("skullstrip: requires the float32 pipeline (not -dt double)\n");
	return 1;
#endif
}
#endif // HAVE_SKULLSTRIP

#endif // HAVE_CONFORM

staticx void nifti_compare(nifti_image *nim, char *fin, double thresh) {
	if (nim->nvox < 1)
		exit(1);
	if (nim->datatype != DT_CALC) {
		printfx("nifti_compare: Unsupported datatype %d\n", nim->datatype);
		exit(1);
	}
	nifti_image *nim2 = nifti_image_read2(fin, 1);
	if (!nim2) {
		printfx("** failed to read NIfTI image from '%s'\n", fin);
		exit(2);
	}
	if ((nim->nx != nim2->nx) || (nim->ny != nim2->ny) || (nim->nz != nim2->nz)) {
		printfx("** Attempted to process images of different sizes %" PRId64 "x%" PRId64 "x%" PRId64 "vs %" PRId64 "x%" PRId64 "x%" PRId64 "\n", nim->nx, nim->ny, nim->nz, nim2->nx, nim2->ny, nim2->nz);
		nifti_image_free(nim2);
		exit(1);
	}
	if (nim->nvox != nim2->nvox) {
		printfx(" Number of volumes differ\n");
		nifti_image_free(nim2);
		exit(1);
	}
	float displacement_mm = max_displacement_mm(nim, nim2);
	if (displacement_mm > 0.5) { // fslmaths appears to use mm not voxel difference to determine alignment, threshold ~0.5mm
		printfx("WARNING:: Inconsistent orientations for individual images in pipeline! (%gmm)\n", displacement_mm);
		printfx(" Will use voxel-based orientation which is probably incorrect - *PLEASE CHECK*!\n");
	}
	in_hdr ihdr = set_input_hdr(nim2);
	if (nifti_image_change_datatype(nim2, nim->datatype, &ihdr) != 0) {
		nifti_image_free(nim2);
		exit(1);
	}
	flt *img = (flt *)nim->data;
	flt *img2 = (flt *)nim2->data;
	size_t differentVox = nim->nvox;
	double sum = 0.0;
	double sum2 = 0.0;
	double maxDiff = 0.0;
	size_t nNotNan = 0;
	size_t nDifferent = 0;
	size_t nHardMismatch = 0;   /* mismatches with a NON-FINITE difference (nan/inf) — these have
	                               no magnitude so they never update maxDiff; must fail regardless */
	for (size_t i = 0; i < nim->nvox; i++) {
		if (!essentiallyEqual(img[i], img2[i])) {
			/* Record the FIRST mismatch location even when the difference is non-finite
			   (fabs(nan/inf) would never beat maxDiff, leaving differentVox at its sentinel
			   and the equality test below falsely exiting 0 for an all-NaN vs finite pair);
			   then track the largest FINITE difference for the report. */
			double d = fabs((double)img[i] - (double)img2[i]);
			if (differentVox >= nim->nvox) differentVox = i;
			if (d > maxDiff) { differentVox = i; maxDiff = d; }
			if (!(d <= (double)FLT_MAX)) nHardMismatch++;   /* d is nan or inf */
			nDifferent++;
		}
		if (isnanx(img[i]) || isnanx(img2[i]))
			continue;
		nNotNan++;
		sum += img[i];
		sum2 += img2[i];
	}
	if (nDifferent == 0) {   /* was `differentVox >= nvox`, which non-finite diffs never cleared */
		// printfx("Images essentially equal\n"); */
		nifti_image_free(nim2);
		exit(0);
	}
	// second pass - one pass correlation is inaccurate or slow
	nNotNan = MAX(1, nNotNan);
	flt mn = INFINITY; // do not set to item 1, in case it is nan
	flt mx = -INFINITY;
	flt sd = 0.0;
	flt ave = sum / nNotNan;
	flt mn2 = INFINITY;
	flt mx2 = -INFINITY;
	flt sd2 = 0.0;
	flt ave2 = sum2 / nNotNan;
	// for i := 0 to (n - 1) do
	//  sd := sd + sqr(y[i] - mn);
	// sd := sqrt(sd / (n - 1));
	double sumDx = 0.0;
	for (size_t i = 0; i < nim->nvox; i++) {
		if (isnanx(img[i]) || isnanx(img2[i]))
			continue;
		mn = MIN(mn, img[i]);
		mx = MAX(mx, img[i]);
		sd += sqr(img[i] - ave);
		mn2 = MIN(mn2, img2[i]);
		mx2 = MAX(mx2, img2[i]);
		sd2 += sqr(img2[i] - ave2);
		sumDx += (img[i] - ave) * (img2[i] - ave2);
	}
	double r = 0.0;
	nNotNan = MAX(2, nNotNan);
	if (nim->nvox < 2) {
		sd = 0.0;
		sd2 = 0.0;
	} else {
		sd = sqrt(sd / (nNotNan - 1));
		// if (sd != 0.0) sd = 1.0/sd;
		sd2 = sqrt(sd2 / (nNotNan - 1));
		// if (sd2 != 0.0) sd2 = 1.0/sd2;
		if ((sd * sd2) != 0.0)
			r = sumDx / (sd * sd2 * (nNotNan - 1));
		// r = r / (nim->nvox - 1);
	}
	r = MIN(r, 1.0);
	r = MAX(r, -1.0);
	printfx("Images Differ: Correlation r = %g, identical voxels %d%%\n", r, (int)floor(100.0 * (1.0 - (double)nDifferent / (double)nim->nvox)));
	if (nNotNan < nim->nvox) {
		printfx("  %" PRId64 " voxels have a NaN in at least one image.\n", nim->nvox - nNotNan);
		printfx("  Descriptives consider voxels that are numeric in both images.\n");
	}
	printfx("  Most different voxel %g vs %g (difference %g)\n", img[differentVox], img2[differentVox], maxDiff);
	printfx("  Most different voxel %.8g vs %.8g (difference %g)\n", img[differentVox], img2[differentVox], maxDiff);
	int nvox3D = nim->nx * nim->ny * MAX(nim->nz, 1);
	int nVol = nim->nvox / nvox3D;
	size_t vx[4];
	vx[3] = differentVox / nvox3D;
	vx[2] = (differentVox / (nim->nx * nim->ny)) % nim->nz;
	vx[1] = (differentVox / nim->nx) % nim->ny;
	vx[0] = differentVox % nim->nx;
	printfx("  Most different voxel location %zux%zux%zu volume %zu\n", vx[0], vx[1], vx[2], vx[3]);
	printfx("Image 1 Descriptives\n");
	printfx(" Range: %g..%g Mean %g StDev %g\n", mn, mx, ave, sd);
	printfx("Image 2 Descriptives\n");
	printfx(" Range: %g..%g Mean %g StDev %g\n", mn2, mx2, ave2, sd2);
	// V1 comparison - EXIT_SUCCESS if all vectors are parallel (for DWI up vector [1 0 0] has same direction as down [-1 0 0])
	if (nVol != 3) {
		nifti_image_free(nim2);
		if (maxDiff > thresh || nHardMismatch > 0)   /* a non-finite mismatch always fails */
			exit(1);
		printfx("Maximum difference acceptable (less than threshold %g)\n", thresh);
		exit(0);
	}
	if (nHardMismatch > 0) {
		nifti_image_free(nim2);
		exit(1);
	}
	int allParallel = 1;
	// niimath ft_V1 -compare nt_V1
	for (size_t i = 0; i < nvox3D; i++) {
		// check angle of two vectors... assume unit vectors
		flt v[3]; // vector, image 1
		v[0] = img[i];
		v[1] = img[i + nvox3D];
		v[2] = img[i + nvox3D + nvox3D];
		flt v2[3]; // vector, image 2
		v2[0] = img2[i];
		v2[1] = img2[i + nvox3D];
		v2[2] = img2[i + nvox3D + nvox3D];
		flt x[3]; // cross product
		x[0] = (v[1] * v2[2]) - (v[2] * v2[1]);
		x[1] = (v[2] * v2[0]) - (v[0] * v2[2]);
		x[2] = (v[0] * v2[1]) - (v[1] * v2[0]);
		flt len = sqrt((x[0] * x[0]) + (x[1] * x[1]) + (x[2] * x[2]));
		if (len > 0.01) {
			allParallel = 0;
			// printfx("[%g %g %g] vs [%g %g %g]\n", v[0],v[1], v[2], v2[0], v2[1], v2[2]);
			break;
		}
	}
	if (allParallel) {
		printfx("Despite polarity differences, all vectors are parallel.\n");
		nifti_image_free(nim2);
		exit(0);
	}
	nifti_image_free(nim2);
	if (maxDiff > thresh)
		exit(1);
	printfx("Maximum difference acceptable (less than threshold %g)\n", thresh);
	exit(0);
} // nifti_compare()

// unifize wrapper: always processes in float internally
staticx int nifti_unifize(nifti_image *nim, int do_gm) {
	if (nim->datatype != DT_CALC) return 1;
	int nx = (int)nim->nx, ny = (int)nim->ny, nz = (int)nim->nz;
#ifdef DT32
	return unifize_image((float *)nim->data, nx, ny, nz, nim->dx, nim->dy, nim->dz, do_gm);
#else
	size_t nvox3D = (size_t)nx * ny * nz;
	float *tmp = (float *)malloc(nvox3D * sizeof(float));
	if (!tmp) return 1;
	double *dd = (double *)nim->data;
	for (size_t i = 0; i < nvox3D; i++) tmp[i] = (float)dd[i];
	int ret = unifize_image(tmp, nx, ny, nz, nim->dx, nim->dy, nim->dz, do_gm);
	if (ret == 0)
		for (size_t i = 0; i < nvox3D; i++) dd[i] = (double)tmp[i];
	free(tmp);
	return ret;
#endif
}

/* argv[argc] is the output name (op-loop gotcha): a sub-option there would silently become the file name */
staticx int subopt_as_output(const char *op, const char *name, const char *const *opts) {
	for (; *opts; opts++)
		if (!strcmp(name, *opts)) {
			printfx("%s: '%s' is in the output-name position; it is an option, not a filename\n", op, name);
			return 1;
		}
	return 0;
}

#ifdef HAVE_N4
// A -mask/-weight image for -n4: same voxel grid as the input, returned as float32 voxels.
static float *n4_read_aux(const char *fn, const nifti_image *nim, const char *what) {
	nifti_image *im = nifti_image_read(fn, 1);
	if (!im) {
		printfx("-n4: failed to read %s image '%s'\n", what, fn);
		return NULL;
	}
	float *out = NULL;
	if (im->nx != nim->nx || im->ny != nim->ny || im->nz != nim->nz || im->nvox != (size_t)im->nx * im->ny * im->nz) {
		printfx("-n4: %s image '%s' must be a 3D image on the input's grid (%lldx%lldx%lld)\n", what, fn,
		        (long long)nim->nx, (long long)nim->ny, (long long)nim->nz);
	} else if (!(max_displacement_mm(im, (nifti_image *)nim) <= 0.001f)) { // same gate as --qc and -moco
		printfx("-n4: %s image '%s' has a different voxel-to-world transform; reslice it onto the input first\n", what, fn);
	} else {
		in_hdr ihdr = set_input_hdr(im);
		if ((im->datatype == DT_FLOAT32 && (im->scl_slope == 0.0f || im->scl_slope == 1.0f) && im->scl_inter == 0.0f) ||
		    !nifti_image_change_datatype(im, DT_FLOAT32, &ihdr)) {
			out = (float *)im->data;
			im->data = NULL; // keep the voxels, free the header
		} else
			printfx("-n4: failed to convert %s image '%s' to float32\n", what, fn);
	}
	nifti_image_free(im);
	return out;
}

// "50x50x30" -> up to max positive integers; returns the count, 0 if malformed.
static int n4_parse_list(const char *s, int *v, int max) {
	int n = 0;
	while (*s && n < max) {
		char *end;
		long x = strtol(s, &end, 10);
		if (end == s || x < 0 || x > 100000) return 0;
		v[n++] = (int)x;
		if (*end == 'x' && end[1]) end++; // "50x" (trailing x) is malformed
		else if (*end) return 0;
		s = end;
	}
	return *s ? 0 : n;
}

static const char *const n4_opts[] = {"-mask", "-weight", "-shrink", "-iter", "-convergence", "-bspline",
                                     "-bins", "-fwhm", "-wiener", "-rescale", "-field", NULL};

static int n4_is_opt(const char *a) {
	for (const char *const *o = n4_opts; *o; o++)
		if (!strcmp(a, *o)) return 1;
	return 0;
}

// -n4 [options]: N4 bias-field correction of a 3D image (n4/, an Apache-2.0 port of ITK/ANTs N4).
staticx int nifti_n4_wrap(nifti_image *nim, int *pac, int argc, char *argv[], const char *fout, gzModes gzMode) {
	int ac = *pac, rc = 1;
	const char *fmask = NULL, *fweight = NULL, *ffield = NULL;
	N4Params p;
	n4_default_params(&p);
	while (ac < argc && n4_is_opt(argv[ac])) {
		if (ac + 1 >= argc) {
			printfx("-n4 %s requires a value\n", argv[ac]);
			return 1;
		}
		const char *o = argv[ac], *v = argv[ac + 1];
		char *end = NULL;
		int bad = 0;
		if (!strcmp(o, "-mask")) fmask = v;
		else if (!strcmp(o, "-weight")) fweight = v;
		else if (!strcmp(o, "-field")) ffield = v;
		else if (!strcmp(o, "-shrink")) bad = n4_parse_list(v, &p.shrink, 1) != 1 || p.shrink < 1;
		else if (!strcmp(o, "-bins")) bad = n4_parse_list(v, &p.bins, 1) != 1 || p.bins < 2;
		else if (!strcmp(o, "-rescale")) bad = n4_parse_list(v, &p.rescale, 1) != 1 || p.rescale > 1;
		else if (!strcmp(o, "-iter")) {
			p.levels = n4_parse_list(v, p.iterations, N4_MAX_LEVELS);
			bad = p.levels < 1;
		} else if (!strcmp(o, "-bspline")) {
			int mesh[3];
			if (strchr(v, 'x')) { // mesh resolution per axis (ANTs -b AxBxC)
				bad = n4_parse_list(v, mesh, 3) != 3 || !mesh[0] || !mesh[1] || !mesh[2];
				for (int d = 0; d < 3 && !bad; d++) p.control_points[d] = mesh[d] + N4_SPLINE_ORDER;
			} else { // knot spacing in mm (ANTs -b d)
				p.spline_distance = strtod(v, &end);
				bad = *end || !(p.spline_distance > 0.0);
			}
		} else {
			double x = strtod(v, &end);
			bad = *end || !isfinite((float)x) || x < 0.0; // N4 uses these as float, as ITK does
			if (!strcmp(o, "-convergence")) p.convergence = x;
			else if (!strcmp(o, "-fwhm")) { p.fwhm = x; bad |= !((float)x > 0.0f); }
			else p.wiener = x;
		}
		if (bad) {
			printfx("-n4 %s: invalid value '%s'\n", o, v);
			return 1;
		}
		ac += 2;
	}
	if (ac == argc && subopt_as_output("-n4", argv[argc], n4_opts)) return 1;
	*pac = ac - 1; // the op loop advances past the last consumed argument
	int nx = (int)nim->nx, ny = (int)nim->ny, nz = (int)nim->nz;
	size_t nvox = (size_t)nx * ny * nz;
	if (nim->nvox != nvox) {
		printfx("-n4: only 3D images are supported\n");
		return 1;
	}
	float *data = NULL, *weight = NULL, *maskf = NULL, *field = NULL;
	uint8_t *mask = NULL;
#ifdef DT32
	data = (float *)nim->data;
#else
	data = (float *)malloc(nvox * sizeof(float));
	if (!data) return 1;
	for (size_t i = 0; i < nvox; i++) data[i] = (float)((double *)nim->data)[i];
#endif
	for (size_t i = 0; i < nvox; i++)
		if (!isfinite(data[i])) {
			printfx("-n4: the input has a non-finite value at voxel %zu\n", i);
			goto done;
		}
	if (fweight) {
		if (!(weight = n4_read_aux(fweight, nim, "-weight"))) goto done;
		for (size_t i = 0; i < nvox; i++)
			if (!isfinite(weight[i])) {
				printfx("-n4: -weight has a non-finite value at voxel %zu\n", i);
				goto done;
			}
	}
	if (fmask) {
		if (!(maskf = n4_read_aux(fmask, nim, "-mask")) || !(mask = (uint8_t *)malloc(nvox))) goto done;
		for (size_t i = 0; i < nvox; i++) mask[i] = maskf[i] != 0.0f;
	}
	if (ffield && !(field = (float *)malloc(nvox * sizeof(float)))) goto done;
	float mm = (float)xyz_units_to_mm(nim->xyz_units);   // -bspline spacing is in mm
	if (n4_correct(data, mask, weight, nx, ny, nz, nim->dx * mm, nim->dy * mm, nim->dz * mm, &p, field)) goto done;
#ifndef DT32
	for (size_t i = 0; i < nvox; i++) ((double *)nim->data)[i] = data[i];
#endif
	if (ffield) { // ANTs' bias-field output: exp(log field), written on the input's header
		void *saved = nim->data;
#ifdef DT32
		for (size_t i = 0; i < nvox; i++) field[i] = expf(field[i]);
		nim->data = field;
#else
		double *fd = (double *)malloc(nvox * sizeof(double));
		if (!fd) goto done;
		for (size_t i = 0; i < nvox; i++) fd[i] = exp(field[i]);
		nim->data = fd;
#endif
		// check=0: overwrite like the main output; the restore below must not fail or fname is left NULL
		int bad = nifti_set_filenames(nim, ffield, 0, 1) || nifti_save(nim, "", gzMode);
#ifndef DT32
		free(nim->data);
#endif
		nim->data = saved;
		nifti_set_filenames(nim, fout, 0, 1);
		if (bad) {
			printfx("-n4: failed to write -field '%s'\n", ffield);
			goto done;
		}
	}
	rc = 0;
done:
#ifndef DT32
	free(data);
#endif
	free(weight); free(maskf); free(mask); free(field);
	return rc;
}
#endif // HAVE_N4

#ifdef HAVE_ALLINEATE
#ifdef DT32
/* (al_nim_deep_copy removed: -master now estimates the affine once via
   nii_allineate_estimate and applies it once onto the master grid, so it no longer needs
   to preserve a pre-fit copy of the moving image.) */

/* --- -savemat / -applymat JSON I/O (ported from the standalone allineate project so
   niimath is a superset). The affine is world-space FIXED(base)->MOVING(source) mm — the
   same "pull"/resampling convention nii_apply_affine consumes. Compiled once (DT32). --- */

/* Emit `s` as a JSON string literal (escape \, ", and control bytes). */
static void al_json_str(FILE *f, const char *s) {
	fputc('"', f);
	for (const unsigned char *p = (const unsigned char *)(s ? s : ""); *p; p++) {
		switch (*p) {
			case '\\': fputs("\\\\", f); break;
			case '"':  fputs("\\\"", f); break;
			case '\b': fputs("\\b", f);  break;
			case '\f': fputs("\\f", f);  break;
			case '\n': fputs("\\n", f);  break;
			case '\r': fputs("\\r", f);  break;
			case '\t': fputs("\\t", f);  break;
			default:
				if (*p < 0x20) fprintf(f, "\\u%04x", (unsigned)*p);
				else fputc(*p, f);
		}
	}
	fputc('"', f);
}

static void al_json_mat44(FILE *f, mat44 m, const char *key) {
	fprintf(f, "  \"%s\": [\n", key);
	for (int i = 0; i < 4; i++)
		fprintf(f, "    [%.10g, %.10g, %.10g, %.10g]%s\n",
		        m.m[i][0], m.m[i][1], m.m[i][2], m.m[i][3], i < 3 ? "," : "");
	fprintf(f, "  ]");
}

/* Save the fitted world-space FIXED->MOVING affine as self-describing JSON. Returns 0 on success. */
static int al_write_affine_json(const char *path, mat44 fwd, const char *engine,
                                int dof, const char *cost_name,
                                const char *fixed_name, const char *moving_name,
                                const char *weight_name) {
	FILE *f = fopen(path, "w");
	if (!f) { fprintf(stderr, "Failed to open '%s' for -savemat\n", path); return 1; }
	mat44 inv = nifti_mat44_inverse(fwd);
	fprintf(f, "{\n");
	fprintf(f, "  \"type\": \"allineate_affine\",\n");
	fprintf(f, "  \"version\": 1,\n");
	fprintf(f, "  \"space\": \"world\",\n");
	fprintf(f, "  \"units\": \"mm\",\n");
	fprintf(f, "  \"engine\": "); al_json_str(f, engine); fprintf(f, ",\n");
	fprintf(f, "  \"dof\": %d,\n", dof);
	fprintf(f, "  \"cost\": "); al_json_str(f, cost_name); fprintf(f, ",\n");
	fprintf(f, "  \"fixed\": "); al_json_str(f, fixed_name ? fixed_name : ""); fprintf(f, ",\n");
	fprintf(f, "  \"moving\": "); al_json_str(f, moving_name ? moving_name : ""); fprintf(f, ",\n");
	/* Record the fine-stage region weight so two materially different fits (whole-head vs
	   ROI-weighted) have distinguishable provenance. Omitted entirely when unweighted. */
	if (weight_name) { fprintf(f, "  \"weight\": "); al_json_str(f, weight_name); fprintf(f, ",\n"); }
	/* NOTE: keep the literal token `fixed_to_moving` OUT of this comment value — al_read_affine_json
	   locates the matrix by strstr("\"fixed_to_moving\"") and would match a comment occurrence first. */
	fprintf(f, "  \"comment\": \"the saved matrix maps FIXED (stationary) world-mm to MOVING "
	           "(source) world-mm: the pull/resampling transform. Its inverse is the second matrix. "
	           "It is relative to the ORIGINAL (un-seeded) moving header — any -com/-sym/-sagseed "
	           "seed is composed out — so -applymat replays it correctly on the original input.\",\n");
	al_json_mat44(f, fwd, "fixed_to_moving"); fprintf(f, ",\n");
	al_json_mat44(f, inv, "moving_to_fixed"); fprintf(f, "\n");
	fprintf(f, "}\n");
	int write_error = ferror(f);
	int close_error = fclose(f);
	if (write_error || close_error) {
		fprintf(stderr, "Failed to write '%s' for -savemat\n", path);
		return 1;
	}
	return 0;
}

/* Read the 4x4 "fixed_to_moving" matrix from a -savemat JSON. Minimal parser: slurp the
   file, anchor on the `"fixed_to_moving" : [` KEY (a `:`+`[` after the token, so a filename
   value that happens to equal the token is not matched), then read EXACTLY 16 numbers
   bounded by the matching outer `]` (bracket depth) — a truncated array errors instead of
   scanning past into the following inverse matrix. Returns 0 on success. */
static int al_read_affine_json(const char *path, mat44 *out) {
	FILE *f = fopen(path, "rb");
	if (!f) { fprintf(stderr, "Failed to open matrix '%s'\n", path); return 1; }
	if (fseek(f, 0, SEEK_END) != 0) { fclose(f); fprintf(stderr, "Cannot read '%s'\n", path); return 1; }
	long n = ftell(f);
	if (n <= 0 || n > (1L << 20)) { fclose(f); fprintf(stderr, "Bad matrix file size '%s'\n", path); return 1; }
	rewind(f);
	char *buf = (char *)malloc((size_t)n + 1);
	if (!buf) { fclose(f); fprintf(stderr, "Memory allocation failed\n"); return 1; }
	size_t got = fread(buf, 1, (size_t)n, f);
	fclose(f);
	buf[got] = '\0';
	/* Anchor on the KEY: a `:` then `[` after the token. Keep searching later occurrences so
	   an earlier JSON VALUE equal to "fixed_to_moving" doesn't shadow the real key. */
	char *p = NULL;
	for (char *q = strstr(buf, "\"fixed_to_moving\""); q; q = strstr(q + 1, "\"fixed_to_moving\"")) {
		char *r = q + strlen("\"fixed_to_moving\"");
		while (*r == ' ' || *r == '\t' || *r == '\n' || *r == '\r') r++;
		if (*r != ':') continue;
		r++;
		while (*r == ' ' || *r == '\t' || *r == '\n' || *r == '\r') r++;
		if (*r != '[') continue;
		p = r;   /* r is at the outer '[' */
		break;
	}
	if (!p) { free(buf); fprintf(stderr, "'%s' has no \"fixed_to_moving\": [ ... ] matrix\n", path); return 1; }
	/* Read numbers until the matching outer ']' (depth back to 0). `closed` guards against a
	   truncated array that happens to hold 16 numbers but is never closed. */
	int depth = 0, count = 0, closed = 0;
	float vals[16];
	for (; *p; p++) {
		if (*p == '[') { depth++; }
		else if (*p == ']') { if (--depth == 0) { closed = 1; break; } }
		else if ((*p >= '0' && *p <= '9') || *p == '-' || *p == '+' || *p == '.') {
			if (count >= 16) { free(buf); fprintf(stderr, "'%s': fixed_to_moving has more than 16 numbers\n", path); return 1; }
			char *end;
			vals[count] = strtof(p, &end);
			if (end == p) { free(buf); fprintf(stderr, "'%s': malformed number in fixed_to_moving\n", path); return 1; }
			count++;
			p = end - 1;   /* -1: the loop's p++ advances past the number */
		}
	}
	free(buf);
	if (!closed) { fprintf(stderr, "'%s': fixed_to_moving array is not terminated (missing ']')\n", path); return 1; }
	if (count != 16) { fprintf(stderr, "'%s': fixed_to_moving has %d numbers, expected 16\n", path, count); return 1; }
	for (int i = 0; i < 4; i++)
		for (int j = 0; j < 4; j++)
			out->m[i][j] = vals[i*4 + j];
	return 0;
}
#endif

#ifdef DT32
/* The world-space FIXED->MOVING affine of the last successful nifti_allineate_wrap fit,
   relative to the ORIGINAL moving frame (seed-composed), exactly what -savemat writes. Lets --qc --air take the transform
   without a JSON round trip through the filesystem. */
static mat44 al_wrap_last_fit;
static int al_wrap_last_fit_valid = 0;
#endif

staticx int nifti_allineate_wrap(nifti_image *nim, char *basefile, char *movingfile, al_opts opts) {
#ifdef DT32
	al_wrap_last_fit_valid = 0;
	int interp = (opts.final_interp == AL_INTERP_DEFAULT) ? AL_INTERP_CUBIC : opts.final_interp;
	/* Use the ORIGINAL input filename for -savemat provenance, not nim->fname — the latter was
	   already overwritten with the OUTPUT path by nifti_set_filenames before the op loop. */
	const char *moving_name = (movingfile && movingfile[0]) ? movingfile : "";

	/* --- -applymat: apply a saved world-space FIXED->MOVING matrix (from -savemat) and
	   reslice `nim` onto the base (target) grid. Does NO registration, so it is exclusive
	   with the registration/seed options. `base` here is the OUTPUT GRID. --- */
	if (opts.applymat) {
		if (opts.fast || opts.savemat || opts.sym || opts.com || opts.master || opts.zoom || !opts.sagseed ||
		    (opts.cli_set & (AL_CLI_COST | AL_CLI_WARP | AL_CLI_INTERP | AL_CLI_CMASS)) ||
		    opts.source_automask || opts.dark_automask || opts.weight) {
			printfx("** -applymat does no registration; it cannot be combined with registration/seed options (-cost/-warp/-interp/-cmass/-source_automask/-dark_automask/-weight/-savemat/-sym/-com/-master/-zoom/-nosagseed)\n");
			return 1;
		}
		nifti_image *tgt = nifti_image_read(basefile, 0);   /* geometry only */
		if (!tgt) { printfx("** failed to read -applymat target grid '%s'\n", basefile); return 1; }
		mat44 ftm;
		float amfill = al_image_fillv(opts.fillmode, nim);
		int arc = al_read_affine_json(opts.applymat, &ftm) ||
		          nii_apply_affine(nim, tgt, ftm, interp, amfill);
		nifti_image_free(tgt);
		if (arc) { printfx("** -applymat failed\n"); return 1; }
		return 0;
	}

	/* Registration operates on a single 3D volume (the shared allineate/coreg_fast engines reject
	   4D). Scoped to the REGISTRATION path only (after the -applymat early-return above, which does
	   no registration and rejects 4D itself via al_dims_ok). A genuine 4D moving image registers
	   its FIRST volume (== a preceding '-crop 0 1') with a warning; a >4D vector/tensor image
	   (nu/nv/nw > 1) is rejected rather than silently treated as 4D. (-deface keeps rejecting 4D —
	   a face mask covers one volume, so cropping would leave faces in a discarded 2..N.) */
	if (MAX(nim->nu, 1) > 1 || MAX(nim->nv, 1) > 1 || MAX(nim->nw, 1) > 1) {
		printfx("** -allineate: >4D (vector/tensor) moving image not supported; reduce to 3D first\n");
		return 1;
	}
	if (MAX(nim->nt, 1) > 1) {
		printfx("allineate processing the first volume of a 4D image. Alternatively, use '-crop' or '-Tmean' before allineate\n");
		if (nifti_crop(nim, 0, 1) != 0) {
			printfx("** failed to extract the first volume from the 4D moving image\n");
			return 1;
		}
	}

	if (nii_reject_oversize_aux(basefile, "registration base")) // reject a huge base before load
		return 1;
	nifti_image *base = nifti_image_read(basefile, 1);
	if (!base) {
		printfx("** failed to read base image from '%s'\n", basefile);
		return 1;
	}
	/* -master: register at the base resolution but reslice the result onto this grid
	   (must share the base world frame, e.g. a higher-res template). */
	nifti_image *master = NULL;
	if (opts.master) {
		/* Only the master's geometry (dims + sform/qform) is used — the reslice adopts its
		   grid and never reads its voxels — so read the header only (read_data=0). */
		master = nifti_image_read(opts.master, 0);
		if (!master) {
			printfx("** failed to read -master grid from '%s'\n", opts.master);
			nifti_image_free(base);
			return 1;
		}
	}
	/* Default cost is the fast SPM/FLIRT-inspired engine: a bare -allineate with no explicit
	   -cost selects adaptive `-cost fast`/`fastx`. An explicit fast selector or ordinary cost
	   is honored as given. -cmass/-nocmass/-com apply to the fast engine too. When fast is the
	   DEFAULT (not an explicit -cost fast), a fast failure falls back to the robust Hellinger
	   engine below, so a bare -allineate never regresses on inputs too small/degenerate for the
	   fast multiresolution pyramid (e.g. tiny synthetic volumes). */
	/* Default-fast engages only when the user gave nothing the fast engine cannot honor.
	   -zoom/-warp/-interp/-source_automask/-dark_automask are ordinary-engine features the fast
	   block rejects; if any is present WITHOUT an explicit -cost fast, stay on the ordinary engine
	   rather than defaulting to fast and erroring. -com and -sym/-symd/-symb are header-only seeds
	   applied below to BOTH engines (the fast engine just starts from the seeded pose), so they do
	   NOT disable default-fast. An explicit -cost fast + a rejected option still errors (opts.fast
	   is CLI-set, not defaulted). */
	int fast_incompatible = opts.zoom || opts.source_automask || opts.dark_automask ||
	                        (opts.cli_set & (AL_CLI_WARP | AL_CLI_INTERP));
	int fast_default = !opts.fast && !(opts.cli_set & AL_CLI_COST) && !fast_incompatible;
	if (fast_default)
		opts.fast = AL_ENGINE_FAST_X;

	/* -weight is an AFNI 3dAllineate-style graded base-space weight honored by BOTH engines: the
	   ordinary engine (hel/lpc/lpa/ls) loads it internally via al_load_user_weight, replacing its
	   manufactured autoweight; the fast engine loads it in its branch below. Preflight the header
	   ONCE here (fail-closed on a huge/malformed weight) because the ordinary engine's internal
	   load has no oversize gate. */
	if (opts.weight && nii_reject_oversize_aux(opts.weight, "weight image")) {
		nifti_image_free(base); if (master) nifti_image_free(master); return 1;
	}
	/* Reject stdin for -weight: only the moving image may be piped, and its cached buffer would
	   otherwise be re-read and mistaken for a plausible weight when dims match. */
	if (opts.weight && !strcmp(opts.weight, "-")) {
		printfx("** -weight does not support stdin ('-'); give a weight-image file\n");
		nifti_image_free(base); if (master) nifti_image_free(master); return 1;
	}

	/* Header-seed pre-steps applied to the moving image (nim) BEFORE the fit and consumed by
	   EITHER engine (superset of the standalone allineate): -com resets the origin to the
	   brightness center of mass; -sym/-symd/-symb fold a midsagittal-plane correction into the
	   header, and -sagseed (default on) then recovers the 3 in-MSP DOF -sym is blind to via a
	   constrained fit to the base. The seeds are header-only (no data reslice), so the fast
	   engine's coreg_fast_estimate and the ordinary engine both simply start from the seeded pose.
	   A header-mutating seed (-com/-sym) fits a matrix relative to the SEEDED moving world frame;
	   for -savemat we capture the original frame first and compose the saved matrix back to it
	   (M' = S_orig*inv(S_seed)*M, identity if unseeded) so -applymat reproduces on the ORIGINAL
	   un-seeded input. */
	int seeded = opts.com || opts.sym; /* header-only reads; needed by -savemat and al_wrap_last_fit */
	mat44 S_orig, S_seed;
	if (seeded) al_image_xform_or_pixdim(nim, &S_orig, NULL);
	if (opts.com && nii_center_of_mass(nim)) {
		printfx("** -com failed\n");
		nifti_image_free(base); if (master) nifti_image_free(master); return 1;
	}
	if (opts.sym) {
		/* nim is already DT_FLOAT32 here (niimath converts the chain image to the calc
		   datatype before the op loop), so no float32 conversion is needed. */
		if (nii_symmetry(nim, NULL, 0 /*seed header, no reslice*/, opts.sym_deoblique, opts.dark_automask)) {
			printfx("** -sym failed\n");
			nifti_image_free(base); if (master) nifti_image_free(master); return 1;
		}
		if (opts.sagseed && nii_sagseed(nim, base, opts)) {
			printfx("** -sagseed failed\n");
			nifti_image_free(base); if (master) nifti_image_free(master); return 1;
		}
	}
	if (seeded) al_image_xform_or_pixdim(nim, &S_seed, NULL);

	/* Out-of-FOV output fill: resolved only on the paths that reslice via nii_apply_affine
	   (the fast and -master branches below). The ordinary base-grid path uses nii_allineate,
	   which resolves its own fill from the source it warps — so we do NOT compute it here
	   (al_image_fillv would otherwise waste a full-image float copy + scan for AUTO). */
	int ok;
	if (opts.fast) {
		/* Fast SPM/FLIRT-inspired engine (fast/fastx = adaptive HEL/CR,
		   fasthel = HEL only, fastcr = CR only):
		   estimate the world-mm FIXED->MOVING affine WITHOUT mutating inputs, then reslice
		   `nim` in place onto the base (or -master) grid. The fast engine runs a fixed
		   12-DOF schedule with its own internal sampling/masking, so reject (rather than
		   silently ignore) options it cannot honor — the header contract promises this. */
		if (opts.cli_set & AL_CLI_WARP) {
			printfx("** fast/fastx/fasthel/fastcr does not support -warp (fixed 12-DOF schedule); omit -warp or use a normal cost\n");
			nifti_image_free(base); if (master) nifti_image_free(master); return 1;
		}
		if (opts.cli_set & AL_CLI_INTERP) {
			printfx("** fast/fastx/fasthel/fastcr does not support -interp (internal sampling); use -final for the output interpolation\n");
			nifti_image_free(base); if (master) nifti_image_free(master); return 1;
		}
		if (opts.source_automask || opts.dark_automask) {
			printfx("** fast/fastx/fasthel/fastcr does not support -source_automask/-dark_automask (internal masking)\n");
			nifti_image_free(base); if (master) nifti_image_free(master); return 1;
		}
		if (opts.zoom) {
			printfx("** fast/fastx/fasthel/fastcr does not support -zoom (it relaxes the affine scale range, which the fast engine's fixed scale capture cannot do; use -cost hel)\n");
			nifti_image_free(base); if (master) nifti_image_free(master); return 1;
		}
		/* -com/-sym header seeds were already applied to nim above (shared with the ordinary
		   engine); the fast estimate simply starts from the seeded pose. */
		coreg_fast_opts cfo = coreg_fast_opts_default();
		cfo.cost = cf_cost_from_fast_engine(opts.fast);
		/* -com and -nocmass are strict overrides; otherwise auto-select initialization. */
		cfo.use_cmass = !opts.com &&
		                 !((opts.cli_set & AL_CLI_CMASS) && opts.cmass == AL_CMASS_NONE);
		/* -weight: a base-space region weight for the fast fine stage. Load here and free
		   immediately after the estimate (which only reads it). The estimator boundary owns
		   weight validation (dims + world frame + LS/3D) and its diagnostics. */
		nifti_image *weight_img = NULL;
		if (opts.weight) {
			/* header oversize already preflighted once above (both engines) */
			weight_img = nifti_image_read(opts.weight, 1);
			if (!weight_img) {
				printfx("** failed to read -weight image '%s'\n", opts.weight);
				nifti_image_free(base); if (master) nifti_image_free(master); return 1;
			}
			cfo.weight = weight_img;
			fprintf(stderr, " + Fine-stage region weighting from '%s'\n", opts.weight);
		}
		coreg_fast_result res;
		ok = coreg_fast_estimate(nim, base, &cfo, &res);
		nifti_image_free(weight_img); weight_img = NULL;
		if (ok && fast_default) {
			/* The DEFAULT fast engine could not register this image (too small/degenerate for its
			   pyramid). Fall back to the robust Hellinger engine so a bare -allineate never
			   regresses. An explicit fast-engine selector still errors rather than silently switching
			   engines. Any -com/-sym header seed was applied to nim above (not by the failed
			   estimate, which does not mutate nim), so the ordinary path below starts from the same
			   seeded pose. A -weight, if given, is honored on the fallback too — the ordinary engine
			   loads it internally (al_load_user_weight), so the region request is not lost. */
			fprintf(stderr, " + fast registration failed; falling back to -cost hel\n");
			opts.fast = 0;
			opts.cost = AL_COST_HELLINGER;
		} else if (ok)
			printfx("** fast registration failed\n");
		else {
			ok = nii_apply_affine(nim, master ? master : base, res.fixed_to_moving, interp,
			                      al_image_fillv(opts.fillmode, nim));
			if (!ok) {
				mat44 save_mat = res.fixed_to_moving;
				if (seeded) {
					mat44 seeded_to_original = nifti_mat44_mul(S_orig, nifti_mat44_inverse(S_seed));
					save_mat = nifti_mat44_mul(seeded_to_original, save_mat);
				}
				al_wrap_last_fit = save_mat;
				al_wrap_last_fit_valid = 1;
			}
			if (!ok && opts.savemat) {
				mat44 save_mat = al_wrap_last_fit;
				const char *fc = (res.resolved_cost == CF_COST_LS) ? "ls" :
				                 (res.resolved_cost == CF_COST_HEL) ? "hel" :
				                 (res.resolved_cost == CF_COST_CR) ? "cr" : "hel+cr";
				if (al_write_affine_json(opts.savemat, save_mat, "coreg_fast",
				                         res.resolved_dof, fc, basefile, moving_name, opts.weight))
					ok = 1;
				else
					fprintf(stderr, " + Saved affine to '%s'\n", opts.savemat);
			}
		}
	}
	if (!opts.fast) {
		/* Normal allineate engine (an explicit non-fast -cost, or the default-fast fallback
		   above). The -com/-sym/-sagseed header seeds were applied to nim above (shared with the
		   fast engine); nim is already seeded, and S_orig/S_seed hold the frames for -savemat
		   composition back to the ORIGINAL, un-seeded input. (-robustfov is a separate chainable
		   niimath op — run it before -allineate to crop first.) */
		mat44 fitmat; int have_fit = 0;
		if (master) {
			/* -master: estimate the affine ONCE without reslicing (the moving image is left
			   untouched), then apply it ONCE onto the master grid. No deep copy, no discarded
			   base-grid reslice. The estimate returns the world affine directly (the -master
			   path does NOT set the g_last_affine global — nii_allineate does), so -savemat
			   below reads `fitmat` here rather than nii_last_affine(). */
			ok = nii_allineate_estimate(nim, base, opts, &fitmat);
			if (!ok) { have_fit = 1; ok = nii_apply_affine(nim, master, fitmat, interp,
			                                               al_image_fillv(opts.fillmode, nim)); }
		} else {
			ok = nii_allineate(nim, base, opts);
			if (!ok) have_fit = (nii_last_affine(&fitmat) == 0);
		}
		if (!ok && have_fit) {
			/* Compose a header-mutating seed back out so the saved matrix is relative to
			   the ORIGINAL moving frame: M' = S_orig * inv(S_seed) * M (identity if unseeded). */
			al_wrap_last_fit = seeded
			    ? nifti_mat44_mul(S_orig, nifti_mat44_mul(nifti_mat44_inverse(S_seed), fitmat))
			    : fitmat;
			al_wrap_last_fit_valid = 1;
			if (opts.savemat) {
				if (al_write_affine_json(opts.savemat, al_wrap_last_fit, "allineate", opts.warp,
				                         al_cost_name(opts.cost), basefile, moving_name, opts.weight))
					ok = 1;
				else
					fprintf(stderr, " + Saved affine to '%s'\n", opts.savemat);
			}
		} else if (!ok && opts.savemat)
			ok = 1;   /* guard the fitmat read: never serialize an unfitted matrix */
	}
	if (master) nifti_image_free(master);
	nifti_image_free(base);
	return ok;
#else
	(void)basefile; (void)opts;
	printfx("'-dt double' does not support allineate\n");
	return 1;
#endif
}

#if defined(DT32) && defined(HAVE_QC) && defined(HAVE_CONFORM) /* nifti_ras */
static nifti_image *nii_dup(const nifti_image *src) {
	nifti_image *d = (nifti_image *)malloc(sizeof(nifti_image));
	if (!d) return NULL;
	*d = *src;
	d->fname = d->iname = NULL;
	d->num_ext = 0;
	d->ext_list = NULL;
	size_t nbytes = (size_t)src->nvox * src->nbyper;
	d->data = malloc(nbytes);
	if (!d->data) { free(d); return NULL; }
	memcpy(d->data, src->data, nbytes);
	return d;
}

/* --qc --air: the masks the air metrics need, built here because the ops are static to
   this templated core. `t1` (float32, 3D) is left untouched. On success *ras is its
   RAS-canonical copy, *head the Otsu head mask and *dist the distance from the head
   boundary into the air (all float32 on the RAS grid), and *vox2tmpl maps RAS voxel
   indices to template mm. Equivalent to the chain
     -ras | -allineate <template> -savemat | -otsu 5 -fillh -close 0.5 3 3 | -binv -edt
   with moving_to_fixed composed onto the RAS voxel->mm affine. Returns 0 on success. */
int nii_qc_air_masks_f32(const nifti_image *t1, const char *template,
                         nifti_image **ras, nifti_image **head, nifti_image **dist, mat44 *vox2tmpl) {
	*ras = *head = *dist = NULL;
	nifti_image *reg = NULL;
	int fail = 1;
	if (!(*ras = nii_dup(t1)) || nifti_ras(*ras)) goto done;
	/* The registration reslices its input, so fit a throwaway copy; only the affine is kept. */
	if (!(reg = nii_dup(*ras))) goto done;
	al_opts opts = al_opts_default();
	if (nifti_allineate_wrap(reg, (char *)template, "", opts) || !al_wrap_last_fit_valid) goto done;
	*vox2tmpl = nifti_mat44_mul(nifti_mat44_inverse(al_wrap_last_fit), xform(*ras));
	if (!(*head = nii_dup(*ras)) || nifti_otsu(*head, 5, 1) || nifti_fillh(*head, 0) ||
	    nifti_close(*head, (flt)0.5, (flt)3, (flt)3)) goto done;
	if (!(*dist = nii_dup(*head))) goto done;
	flt *d = (flt *)(*dist)->data;
	for (size_t i = 0; i < (*dist)->nvox; i++) d[i] = (d[i] > 0) ? 0 : 1; /* -binv */
	if (nifti_edt(*dist)) goto done;
	fail = 0;
done:
	if (reg) nifti_image_free(reg);
	if (fail) {
		if (*ras) nifti_image_free(*ras);
		if (*head) nifti_image_free(*head);
		if (*dist) nifti_image_free(*dist);
		*ras = *head = *dist = NULL;
	}
	return fail;
}
#endif

staticx int nifti_deface_wrap(nifti_image *nim, char *tmplfile, char *maskfile, al_opts opts) {
#ifdef DT32
	/* -deface registers the subject to the template (fast engine by default, or the ordinary
	   Hellinger engine with -cost hel) and reslices the mask onto the subject's native grid.
	   -master and the seed/matrix workflow options are rejected at PARSE time (the dispatch
	   passes AL_CAP_TUNING|AL_CAP_FINAL|AL_CAP_FAST to al_parse_subopts), so they cannot reach
	   here — no post-hoc guard needed. */
	if (nii_reject_oversize_aux(tmplfile, "deface template") ||
		nii_reject_oversize_aux(maskfile, "deface mask")) // reject huge template/mask before load
		return 1;
	nifti_image *tmpl = nifti_image_read(tmplfile, 1);
	if (!tmpl) {
		printfx("** failed to read template image from '%s'\n", tmplfile);
		return 1;
	}
	nifti_image *mask = nifti_image_read(maskfile, 1);
	if (!mask) {
		printfx("** failed to read mask image from '%s'\n", maskfile);
		nifti_image_free(tmpl);
		return 1;
	}
	int ok = nii_deface(nim, tmpl, mask, opts);
	nifti_image_free(tmpl);
	nifti_image_free(mask);
	return ok;
#else
	(void)tmplfile; (void)maskfile; (void)opts;
	printfx("'-dt double' does not support deface\n");
	return 1;
#endif
}

/* -reface: anonymize the loaded subject (nim) by registering it to a template, back-projecting
   a template-space face-replacement SHELL onto the subject grid, and compositing an anonymized
   image in place. Clean-room emulation of AFNI afni_refacer2 -mode_reface (see reface.c/.h). The
   shell is a signed template-space image (>0 insert scaled face, ==0 keep subject, <0 zero). A
   registration weight is REQUIRED (opts.weight, the third positional arg) — AFNI supplies the
   template's registration weight and reface relies on a good fit. The compositing (reface_isola/
   reface_apply) is self-contained; the result is copied back into `nim` (subject grid, float32),
   which the driver then saves. Returns 0 on success, nonzero on error (nim unchanged on error). */
/* Physical voxel volume (mm^3) from the |det| of a world transform's 3x3 linear block, normalized
   for xyz_units. Uses the coded transform actually used to place/reslice the shell rather than the
   pixdim product, so a scaled/sheared sform (or pixdims disagreeing with the coded scale) cannot
   distort the reface coverage ratio and invert the <10% privacy gate. */
staticx double reface_voxvol_mm3(mat44 M, int xyz_units) {
	double det = (double)M.m[0][0] * (M.m[1][1]*M.m[2][2] - M.m[1][2]*M.m[2][1])
	           - (double)M.m[0][1] * (M.m[1][0]*M.m[2][2] - M.m[1][2]*M.m[2][0])
	           + (double)M.m[0][2] * (M.m[1][0]*M.m[2][1] - M.m[1][1]*M.m[2][0]);
	double mm = xyz_units_to_mm(xyz_units);
	return fabs(det) * (mm * mm * mm);
}

staticx int nifti_reface_wrap(nifti_image *nim, char *tmplfile, char *shellfile, al_opts opts) {
#ifdef DT32
	/* Fail fast on a 4D subject (reface_apply rejects it eventually, but only after an expensive
	   fit + aux reads): the face shell covers one volume, so 4D anonymization is ill-defined. */
	if (nim->nvox != (size_t)nim->nx * nim->ny * nim->nz) {
		printfx("** -reface: subject must be a single 3D volume (4D not supported)\n"); return 1;
	}
	if (!opts.weight) { printfx("** -reface requires a weight image: -reface <tmpl> <shell> <weight>\n"); return 1; }
	/* Reject stdin ('-') for every reface auxiliary: they are explicit template-space assets, and a
	   piped primary would make a `nifti_image_read("-")` reuse/misread the input stream — a privacy
	   hazard for an anonymization command (nii_reject_oversize_aux deliberately exempts '-'). */
	if (!strcmp(tmplfile, "-") || !strcmp(shellfile, "-") || !strcmp(opts.weight, "-")) {
		printfx("** -reface: template/shell/weight cannot be stdin ('-'); give explicit files\n"); return 1;
	}
	if (nii_reject_oversize_aux(tmplfile, "reface template") ||
	    nii_reject_oversize_aux(shellfile, "reface shell") ||
	    nii_reject_oversize_aux(opts.weight, "reface weight")) return 1;
	nifti_image *tmpl = nifti_image_read(tmplfile, 1);
	if (!tmpl) { printfx("** failed to read template image from '%s'\n", tmplfile); return 1; }
	nifti_image *shell = nifti_image_read(shellfile, 1);
	if (!shell) { printfx("** failed to read shell image from '%s'\n", shellfile); nifti_image_free(tmpl); return 1; }
	/* Single-volume 3D shell with a USABLE coded transform (it defines the template world frame;
	   a no-form/singular shell cannot be placed relative to the registration). */
	if (shell->nvox != (size_t)shell->nx * shell->ny * shell->nz) {
		printfx("** -reface shell '%s' must be a single-volume 3D image\n", shellfile);
		nifti_image_free(shell); nifti_image_free(tmpl); return 1;
	}
	mat44 sxform;
	if (al_image_xform(shell, &sxform)) {
		printfx("** -reface shell '%s' has no usable coded sform/qform (needed to place it in template space)\n", shellfile);
		nifti_image_free(shell); nifti_image_free(tmpl); return 1;
	}
	/* Convert the shell to physical float32 so the pre/post face-coverage counts read the same
	   values and reface_apply (which requires DT_FLOAT32) can consume it. nim is already float32
	   in the DT32 build. */
	{ in_hdr shdr = set_input_hdr(shell);
	  if (nifti_image_change_datatype(shell, DT_FLOAT32, &shdr) != 0) {
		printfx("** -reface: failed to convert the shell to float32\n");
		nifti_image_free(shell); nifti_image_free(tmpl); return 1;
	  }
	}
	/* Face-coverage diagnostic (anonymization safety): count the shell's face volume in template
	   space; after back-projection, how much mapped into the subject FOV. Physical VOLUME (voxel
	   count x voxel size) so it is independent of the shell-vs-subject resolution difference. */
	size_t shell_n = (size_t)shell->nx * shell->ny * shell->nz;
	const float *sd0 = (const float *)shell->data;
	size_t face_tmpl = 0;
	for (size_t i = 0; i < shell_n; i++) if (sd0[i] > 0.0f) face_tmpl++;
	/* Physical voxel volume from the |det| of the SELECTED transform (sxform = the shell's coded
	   sform/qform used to place/reslice it), NOT the pixdim product: a legal scaled/sheared
	   transform, or pixdims that disagree with the coded scale, would otherwise give a wrong volume
	   and could invert the <10% privacy gate. */
	double vox_tmpl = reface_voxvol_mm3(sxform, shell->xyz_units);
	/* Register the SUBJECT (moving = nim) to the TEMPLATE (fixed) — the well-posed direction, as
	   -deface does. Weight is REQUIRED. Both estimates are NON-mutating (nim is untouched, so the
	   pristine subject is composited). */
	mat44 fixed_to_moving;
	if (opts.fast) {
		coreg_fast_opts cfo = coreg_fast_opts_default();
		cfo.cost = cf_cost_from_fast_engine(opts.fast);
		cfo.use_cmass = !((opts.cli_set & AL_CLI_CMASS) && opts.cmass == AL_CMASS_NONE);
		nifti_image *weight_img = nifti_image_read(opts.weight, 1);
		if (!weight_img) {
			printfx("** failed to read -reface weight image '%s'\n", opts.weight);
			nifti_image_free(shell); nifti_image_free(tmpl); return 1;
		}
		cfo.weight = weight_img;
		coreg_fast_result res;
		int rc = coreg_fast_estimate(nim, tmpl, &cfo, &res);
		nifti_image_free(weight_img);
		if (rc) {
			printfx("** -reface: fast registration failed\n");
			nifti_image_free(shell); nifti_image_free(tmpl); return 1;
		}
		fixed_to_moving = res.fixed_to_moving;
	} else {
		/* Ordinary engine: nii_allineate_estimate honors opts.weight (filename) internally. */
		if (nii_allineate_estimate(nim, tmpl, opts, &fixed_to_moving)) {
			printfx("** -reface: registration failed\n");
			nifti_image_free(shell); nifti_image_free(tmpl); return 1;
		}
	}
	/* Back-project the shell (template frame) -> subject grid, NN (preserve the -/0/+ labels),
	   fill 0. The engine matrix is fixed->moving world; the inverse maps subject world -> template
	   world, exactly what nii_apply_affine samples for each subject voxel. */
	if (nii_apply_affine(shell, nim, nifti_mat44_inverse(fixed_to_moving), AL_INTERP_NN, 0.0f)) {
		printfx("** -reface: shell back-projection onto the subject grid failed\n");
		nifti_image_free(shell); nifti_image_free(tmpl); return 1;
	}
	reface_isola((float *)shell->data, shell->nx, shell->ny, shell->nz);
	{
		const float *sd1 = (const float *)shell->data;
		size_t sub_n = (size_t)shell->nx * shell->ny * shell->nz, face_subj = 0;
		for (size_t i = 0; i < sub_n; i++) if (sd1[i] > 0.0f) face_subj++;
		/* Subject-grid voxel volume in mm^3 (the resliced shell now shares nim's grid), from the
		   |det| of nim's world transform — the same frame nii_apply_affine sampled the shell into —
		   so template-vs-subject comparison is on one physical scale (see vox_tmpl). */
		mat44 nxform; al_image_xform_or_pixdim(nim, &nxform, "reface subject");
		double vox_subj = reface_voxvol_mm3(nxform, nim->xyz_units);
		double face_vol_tot = (double)face_tmpl * vox_tmpl;
		double cov = (face_vol_tot > 0.0) ? ((double)face_subj * vox_subj) / face_vol_tot : 0.0;
		fprintf(stderr, " + reface: %zu face voxels replaced (~%.0f%% of the shell face volume mapped into the subject FOV)\n",
		        face_subj, 100.0 * cov);
		/* FAIL CLOSED for privacy: -reface is an anonymization command, so if almost none of the
		   face shell reached the subject (registration mislocated, or FOV mismatch) refuse to write
		   a possibly-unanonymized image rather than warn-and-succeed. */
		if (cov < 0.10) {
			printfx("** -reface: only ~%.0f%% of the face shell mapped into the subject FOV -- the "
			        "registration likely failed; refusing to write a possibly-unanonymized image\n", 100.0 * cov);
			nifti_image_free(shell); nifti_image_free(tmpl); return 1;
		}
	}
	nifti_image *result = NULL;
	int rc = reface_apply(nim, shell, &result);
	nifti_image_free(shell); nifti_image_free(tmpl);
	if (rc || !result) { printfx("** -reface compositing failed\n"); return 1; }
	/* Write the anonymized result back into `nim` (same subject grid + float32) so the driver
	   saves it. reface_apply allocated `result` on the subject grid, so dims/dtype match nim. */
	memcpy(nim->data, result->data, (size_t)nim->nx * nim->ny * nim->nz * sizeof(float));
	nifti_image_free(result);
	return 0;
#else
	(void)tmplfile; (void)shellfile; (void)opts;
	printfx("'-dt double' does not support reface\n");
	return 1;
#endif
}

#ifdef HAVE_QWARP
/* -qwarp <base>: nonlinear (deformable) registration of the loaded subject (nim, = moving/source)
   to <base> (stationary), an attributed public-domain port of AFNI `3dQwarp -blur 0 3` (qwarp.c/.h).
   This is ONLY the nonlinear stage: nim must ALREADY be unifized + skull-stripped + affine-aligned
   and share the base grid (equal dims + equivalent world frame; qwarp_run validates this to a small
   tolerance and fails hard otherwise). The warped result (on the base grid = nim's grid) is copied
   back into nim, which the driver saves. Serial-safe; OpenMP inside qwarp.c. Returns 0 on success. */
staticx int nifti_qwarp_wrap(nifti_image *nim, char *basefile) {
#ifdef DT32
	/* Fail fast on a 4D subject (qwarp_run rejects it eventually, but only after reading the base):
	   the deformable warp is defined on a single 3D volume. */
	if (nim->nvox != (size_t)nim->nx * nim->ny * nim->nz) {
		printfx("** -qwarp: subject must be a single 3D volume (4D not supported)\n"); return 1;
	}
	if (nii_reject_oversize_aux(basefile, "qwarp base")) return 1;
	nifti_image *base = nifti_image_read(basefile, 1);
	if (!base) { printfx("** failed to read qwarp base image from '%s'\n", basefile); return 1; }
	nifti_image *result = NULL;
	int rc = qwarp_run(nim, base, &result);   /* atomic: result set only on full success */
	nifti_image_free(base);
	if (rc || !result) { printfx("** -qwarp failed\n"); return 1; }
	/* qwarp requires moving & base to share the grid, so the result (base grid) matches nim's dims
	   and float32 datatype. Copy back so the driver saves the warped image. */
	memcpy(nim->data, result->data, (size_t)nim->nx * nim->ny * nim->nz * sizeof(float));
	nifti_image_free(result);
	return 0;
#else
	(void)basefile;
	printfx("'-dt double' does not support qwarp\n");
	return 1;
#endif
}
#endif
#endif

#ifdef HAVE_ROMEO
/* -romeo <mag|none> [options]: ROMEO minimum-spanning-tree phase unwrapping (romeo.c, an MIT
   port of ROMEO.jl + the MriResearchTools.jl helpers its CLI uses).  The magnitude is a REQUIRED
   positional token — pass the literal "none" for magnitude-free unwrapping — because an optional
   positional followed by dashed options is ambiguous with the rest of the niimath chain.  An
   ordinary chain operation: further niimath operations may follow.  DT32 only.

   Side outputs (<out>_mask, <out>_quality[_1..6]) go through nifti_save postfixes on the already
   assigned output filename, NOT through `fin` (which is the INPUT name here).

   The world-transform check is a WARNING, not an error: ROMEO itself does not compare the phase
   and magnitude transforms, so rejecting a mismatch would be a behavioural divergence. */
staticx int nifti_romeo_wrap(nifti_image *nim, char *fin, int *pac, int argc, char *argv[],
	int is_first_op, in_hdr *ihdr, gzModes gzMode) {
#ifdef DT32
	romeo_opts o = romeo_opts_default();
	char *magfile = NULL;
	int ac = *pac;
	if (ac >= argc) {
		printfx("-romeo requires a magnitude image or the literal 'none' (-romeo <mag|none> [options])\n");
		return 1;
	}
	magfile = argv[ac];
	ac++;
	if (romeo_parse_subopts(&ac, argc, argv, &o, "-romeo")) { *pac = ac; return 1; }
	*pac = ac;
	if (magfile && strcmp(magfile, "none") != 0) {
		if (nii_reject_oversize_aux(magfile, "romeo magnitude")) return 1;
	} else magfile = NULL;
	if (o.mask_sel == RM_MASK_FILE && nii_reject_oversize_aux(o.mask_file, "romeo mask")) return 1;
	if (o.mask_sel == RM_MASK_FILE) { // same non-fatal check as the magnitude: equal dims can still be a shifted mask
		nifti_image *kh = nifti_image_read(o.mask_file, 0);
		if (kh) {
			if (max_displacement_mm(nim, kh) > 0.5f)
				printfx("Warning: phase and mask have different spatial transforms (>0.5mm)\n");
			nifti_image_free(kh);
		}
	}
	if (magfile) { // header-only read: warn on a world-frame mismatch, as ROMEO does not check it
		nifti_image *mh = nifti_image_read(magfile, 0);
		if (mh) {
			if (max_displacement_mm(nim, mh) > 0.5f)
				printfx("Warning: phase and magnitude have different spatial transforms (>0.5mm)\n");
			nifti_image_free(mh);
		}
	}
	return romeo_run(nim, magfile, (fin && strcmp(fin, "-")) ? fin : NULL, ihdr, is_first_op, &o, gzMode);
#else
	(void)nim; (void)fin; (void)argc; (void)argv; (void)is_first_op; (void)ihdr; (void)gzMode;
	// consume the sub-options so the error is about the datatype, not a stray token
	{
		romeo_opts o = romeo_opts_default();
		int ac = *pac;
		if (ac < argc) ac++;
		romeo_parse_subopts(&ac, argc, argv, &o, "-romeo");
		*pac = ac;
	}
	printfx("'-dt double' does not support -romeo (phase unwrapping is float32 only)\n");
	return 1;
#endif
}
#endif // HAVE_ROMEO

#ifdef HAVE_MEDIC
/* -unwarp <displacement-map> <axis>: resample the working image through a scalar EPI displacement
   map (millimetres) along one phase-encoding axis.  An ordinary chain operation, DT32 only.

   The map's sign is used as stored -- the axis letter's optional '-' suffix is accepted and
   IGNORED, matching the reference, which applies no sign from the letter (manifest section 3.5).
   Applying it a second time here would double-correct. */
staticx int nifti_unwarp_wrap(nifti_image *nim, int *pac, int argc, char *argv[]) {
#ifdef DT32
	int ac = *pac;
	const char *mapfile, *axis;
	if (ac + 1 >= argc) {
		printfx("-unwarp requires a displacement map and an axis (-unwarp <map> <i|j|k>)\n");
		return 1;
	}
	mapfile = argv[ac];
	axis = argv[ac + 1];
	*pac = ac + 2;
	if (nii_reject_oversize_aux(mapfile, "unwarp displacement map")) return 1;
	return medic_unwarp(nim, mapfile, axis);
#else
	(void)nim; (void)argc; (void)argv;
	if (*pac + 1 < argc) *pac += 2;
	printfx("'-dt double' does not support -unwarp (displacement resampling is float32 only)\n");
	return 1;
#endif
}
#endif // HAVE_MEDIC

/* "-odt char+" and friends: rescale the working image in place so that plain integer conversion
   keeps the data range, and return the scl_slope/scl_inter that undo it.  Zero-preserving when the
   type allows it (inter = 0, slope = max|v|/typemax), so masks and thresholded maps keep exact zeros;
   a char output with negatives falls back to the general affine.  Integer-valued data that already
   fits stays unscaled (byte-identical to the plain type).  Non-finite voxels become 0, as they do in
   the ordinary conversion. */
staticx void nifti_odt_scale(nifti_image *nim, int dtOut, float *slope, float *inter) {
	flt *img = (flt *)nim->data;
	const nvox_t nvox = (nvox_t)nim->nvox;
	double mn = DBL_MAX, mx = -DBL_MAX, tmin = 0.0, tmax = 255.0, s, b;
	int integral = 1;
	nvox_t i;
	*slope = 1.0f; *inter = 0.0f;
	for (i = 0; i < nvox; i++) {
		double v = img[i];
		if (!(v >= -DBL_MAX && v <= DBL_MAX)) { img[i] = 0; continue; }   /* magnitude guard: the TU is -ffast-math */
		if (v < mn) mn = v;
		if (v > mx) mx = v;
		if (v != floor(v)) integral = 0;
	}
	if (mn > mx || mn == mx) return;   /* empty or constant: nothing to spread */
	if (dtOut == DT_INT16) { tmin = INT16_MIN; tmax = INT16_MAX; }
	else if (dtOut == DT_UINT16) { tmax = UINT16_MAX; }
	else if (dtOut == DT_INT32) {
		/* a float32 working image holds integers exactly only to 2^24; beyond that the stored code
		   itself would be rounded, so cap the range to what is representable */
		tmax = (sizeof(flt) == 4) ? 16777215.0 : INT32_MAX;
		tmin = -tmax;
	}
	if (integral && mn >= tmin && mx <= tmax) return;   /* already fits: plain conversion is lossless */
	if (tmin < 0.0 || mn >= 0.0) {   /* zero-preserving */
		b = 0.0;
		s = ((-mn > mx) ? -mn : mx) / ((tmin < 0.0 && -mn > mx) ? -tmin : tmax);
	} else {                          /* unsigned type with negatives: general affine */
		b = mn;
		s = (mx - mn) / tmax;
	}
	for (i = 0; i < nvox; i++) {
		double c = floor((img[i] - b) / s + 0.5);
		if (c < tmin) c = tmin;
		if (c > tmax) c = tmax;
		img[i] = (flt)c;
	}
	*slope = (float)s;
	*inter = (float)b;
}

#ifdef HAVE_REFILL
/* -refill-gefm <phase> <mask> <te1_ms> <te2_ms> [opts], -refill-epifm <phase> <refill_phase> <te_ms> [opts],
   -refill-centre <mask> <dwell_s> <y|y-> [opts], -refill-unwarp <fm> <dwell_s> <y|y-> [opts].
   Positionals sit strictly before the output name (`ac + npos - 1 >= argc` rejects a short
   command line); the optional sub-options after them use the `ac + 1 <= argc` peek, so one
   sitting in the output-name slot is refused rather than becoming the output name.  Each op
   accepts only its own options (`caps`), the al_parse_subopts convention. */
enum { RF_CAP_CLIP = 1, RF_CAP_S = 2, RF_CAP_QTHRESH = 4, RF_CAP_ECHOES = 8, RF_CAP_RAMPFIX = 16 };
static int rf_num(const char *s, double *v) {   /* whole token, finite */
	char *end = NULL;
	*v = strtod(s, &end);
	return (end == s || *end != '\0' || !(*v >= -DBL_MAX && *v <= DBL_MAX)) ? 1 : 0;
}
staticx int nifti_refill_wrap(nifti_image *nim, const char *cmd, int *pac, int argc, char *argv[], gzModes gzMode) {
#ifdef DT32
	refill_opts o = refill_opts_default();
	int ac = *pac, npos, gefm = !strcmp(cmd, "-refill-gefm"), epifm = !strcmp(cmd, "-refill-epifm");
	unsigned caps = gefm ? (RF_CAP_CLIP | RF_CAP_S | RF_CAP_ECHOES) : epifm ? (RF_CAP_CLIP | RF_CAP_S | RF_CAP_QTHRESH | RF_CAP_RAMPFIX) : 0;
	double a = 0.0, b = 0.0;
	const char *p1, *p2, *p3;
	npos = gefm ? 4 : 3;
	if (ac + npos - 1 >= argc) { printfx("%s requires %d arguments before the output name (see -h)\n", cmd, npos); return 1; }
	p1 = argv[ac]; p2 = argv[ac + 1]; p3 = argv[ac + 2];
	if (gefm) { if (rf_num(p3, &a) || rf_num(argv[ac + 3], &b) || a <= 0.0 || b <= 0.0 || a == b) { printfx("%s: echo times must be two different positive numbers in ms\n", cmd); return 1; } }
	else if (epifm) { if (rf_num(p3, &a) || a <= 0.0) { printfx("%s: the echo time must be a positive number in ms\n", cmd); return 1; } }
	else {
		if (rf_num(p2, &a) || a <= 0.0) { printfx("%s: dwell must be a positive number (the effective echo spacing in seconds); got '%s'\n", cmd, p2); return 1; }
		if (strcmp(p3, "y") && strcmp(p3, "y-") && strcmp(p3, "j") && strcmp(p3, "j-")) { printfx("%s: phase-encoding direction must be y or y- (the reference supports no other axis); got '%s'\n", cmd, p3); return 1; }
	}
	ac += npos;
	while (ac <= argc) {   /* argv[argc] is the output name, still a valid pointer: peek it */
		const char *t = argv[ac];
		int need = !strcmp(t, "-clip") ? 2 : !strcmp(t, "-ramp-fix") ? 0 :
			(!strcmp(t, "-s") || !strcmp(t, "-qthresh") || !strcmp(t, "-echoes") || !strcmp(t, "-steps")) ? 1 : -1;
		unsigned cap = !strcmp(t, "-clip") ? RF_CAP_CLIP : !strcmp(t, "-s") ? RF_CAP_S : !strcmp(t, "-qthresh") ? RF_CAP_QTHRESH :
			!strcmp(t, "-echoes") ? RF_CAP_ECHOES : !strcmp(t, "-ramp-fix") ? RF_CAP_RAMPFIX : 0;
		if (need < 0 || (cap && !(caps & cap))) break;   /* not ours: the op loop takes it (e.g. its own -s after -refill-unwarp) */
		if (ac + need >= argc) { printfx("%s: '%s' is in the output-filename slot or lacks its argument(s)\n", cmd, t); return 1; }
		if (need == 2) { if (rf_num(argv[ac + 1], &o.clip_lo) || rf_num(argv[ac + 2], &o.clip_hi) || !(o.clip_lo < o.clip_hi)) { printfx("%s: -clip requires <lo> <hi> in rad/s with lo < hi\n", cmd); return 1; } }
		else if (!strcmp(t, "-s")) { if (rf_num(argv[ac + 1], &o.s) || o.s < 0.0) { printfx("%s: -s requires a smoothness >= 0 (0 disables smoothn)\n", cmd); return 1; } }
		else if (!strcmp(t, "-qthresh")) { if (rf_num(argv[ac + 1], &o.qthresh)) { printfx("%s: -qthresh requires a number\n", cmd); return 1; } }
		else if (!strcmp(t, "-echoes")) {
			char *end = NULL;
			long e1 = strtol(argv[ac + 1], &end, 10), e2 = (end && *end == ',') ? strtol(end + 1, &end, 10) : 0;
			if (*end != '\0' || e1 < 1 || e2 < 1 || e1 == e2 || e1 > INT_MAX || e2 > INT_MAX) { printfx("%s: -echoes requires two distinct 1-based echoes, e.g. 1,3\n", cmd); return 1; }
			o.echo1 = (int)e1; o.echo2 = (int)e2;
		}
		else if (!strcmp(t, "-ramp-fix")) o.ramp_fix = 1;
		else o.steps = argv[ac + 1];
		ac += need + 1;
	}
	*pac = ac;
	if (nii_reject_oversize_aux(p1, "refill input")) return 1;
	if ((gefm || epifm) && nii_reject_oversize_aux(p2, "refill input")) return 1;
	if (gefm) return refill_gefm(nim, p1, p2, a, b, &o, gzMode);
	if (epifm) return refill_epifm(nim, p1, p2, a, &o, gzMode);
	if (!strcmp(cmd, "-refill-centre")) return refill_centre(nim, p1, a, p3, &o, gzMode);
	return refill_unwarp(nim, p1, a, p3, &o, gzMode);
#else
	(void)nim; (void)pac; (void)argc; (void)argv; (void)gzMode;
	printfx("'-dt double' does not support %s (REFILL is float32 only)\n", cmd);
	return 1;
#endif
}
#endif // HAVE_REFILL

#ifdef HAVE_FMAP
/* -fugue <fieldmap> <dwell> <unwarpdir>: correct susceptibility distortion in an EPI using a B0
   fieldmap in rad/s.  An ordinary chain operation, DT32 only.  All three arguments are positional
   and must therefore sit strictly before the output name, so `ac + 2 >= argc` is the right guard
   here -- the `ac + 1 <= argc` peek documented in AGENTS.md is for OPTIONAL trailing sub-options,
   which this op has none of. */
staticx int nifti_fugue_wrap(nifti_image *nim, int *pac, int argc, char *argv[]) {
#ifdef DT32
	int ac = *pac;
	const char *fmapfile, *dir, *dwellstr;
	char *end = NULL;
	double dwell;
	if (ac + 2 >= argc) {
		printfx("-fugue requires a fieldmap, a dwell time and an unwarp direction (-fugue <fieldmap> <dwell_seconds> <x|y|z|x-|y-|z->)\n");
		return 1;
	}
	fmapfile = argv[ac];
	dwellstr = argv[ac + 1];
	dir = argv[ac + 2];
	*pac = ac + 3;
	dwell = strtod(dwellstr, &end);
	/* Reject trailing junk rather than silently accepting the prefix strtod could parse: a
	   transposed command line puts the unwarp direction here, and "y" parses as 0.0. */
	if (!end || end == dwellstr || *end != '\0') {
		printfx("-fugue dwell must be a number (the effective echo spacing in seconds); got '%s'\n", dwellstr);
		return 1;
	}
	if (nii_reject_oversize_aux(fmapfile, "fugue fieldmap")) return 1;
	return fmap_unwarp(nim, fmapfile, dwell, dir);
#else
	(void)nim; (void)argc; (void)argv;
	if (*pac + 2 < argc) *pac += 3;
	printfx("'-dt double' does not support -fugue (fieldmap unwarping is float32 only)\n");
	return 1;
#endif
}

#ifdef HAVE_ROMEO
/* -fmapprep <brain_magnitude> <deltaTE_ms>: build a rad/s B0 fieldmap from a wrapped two-echo
   phase difference.  Both arguments are positional, so `ac + 1 >= argc` is the right guard. */
staticx int nifti_fmapprep_wrap(nifti_image *nim, int *pac, int argc, char *argv[]) {
#ifdef DT32
	int ac = *pac;
	const char *magfile, *testr;
	char *end = NULL;
	double te;
	int debranch = 1;
	if (ac + 1 >= argc) {
		printfx("-fmapprep requires a brain-extracted magnitude and an echo time difference (-fmapprep <magnitude> <deltaTE_ms>)\n");
		return 1;
	}
	magfile = argv[ac];
	testr = argv[ac + 1];
	ac += 2;
	te = strtod(testr, &end);
	if (!end || end == testr || *end != '\0') {
		*pac = ac;
		printfx("-fmapprep deltaTE must be a number (the echo time difference in milliseconds); got '%s'\n", testr);
		return 1;
	}
	/* Optional trailing sub-option, so this peeks ONE PAST the last operand, per the op-loop gotcha
	   in AGENTS.md: argc was decremented so argv[argc] is the output filename, and a lone
	   `-no-debranch` can legally sit either immediately before it (ac < argc, consume it) or IN it
	   (ac == argc, which means the user forgot the output name).  Stopping the scan at `ac < argc`
	   would silently adopt the flag as the output filename and write a file called
	   "-no-debranch" at exit 0. */
	if (ac <= argc && !strcmp(argv[ac], "-no-debranch")) {
		if (ac == argc) {
			*pac = ac;
			printfx("-fmapprep: '-no-debranch' is in the output-filename slot; put it before the output name\n");
			return 1;
		}
		debranch = 0;
		ac++;
	}
	*pac = ac;
	if (nii_reject_oversize_aux(magfile, "fmapprep magnitude")) return 1;
	return fmap_prepare(nim, magfile, te, debranch);
#else
	(void)nim; (void)argc; (void)argv;
	if (*pac + 1 < argc) *pac += 2;
	printfx("'-dt double' does not support -fmapprep (fieldmap preparation is float32 only)\n");
	return 1;
#endif
}
#endif // HAVE_ROMEO
#endif // HAVE_FMAP

#ifdef HAVE_MOCO
#ifdef DT32
/* Does `s` name a sub-brick of the input rather than a file?  It does when every character is a
   decimal digit: that keeps the test decidable without touching the filesystem, so "-ref 7" never
   means one thing on a machine where a file called "7" exists and another where it does not.  A
   file whose name IS all digits can still be passed as "./7".  Returns 1 and sets *out on a
   digits-only string that fits an int, 0 for a filename, -1 for digits that overflow.  Not strtol:
   that accepts a sign and leading whitespace, so a file named "+7" would stop being a filename. */
staticx int moco_volume_index(const char *s, int *out) {
	if (!s || !*s) return 0;
	long long v = 0;
	for (const char *p = s; *p; p++) {
		if (*p < '0' || *p > '9') return 0;
		if (v > (long long)INT_MAX / 10) return -1;
		v = v * 10 + (*p - '0');
		if (v > (long long)INT_MAX) return -1;
	}
	*out = (int)v;
	return 1;
}

/* Supported NIfTI outputs never end in .1D, so requiring the suffix keeps the parameter-file and
   image namespaces disjoint. */
staticx int moco_not_1d(const char *s) {
	size_t n = s ? strlen(s) : 0;
	return n < 3 || strcmp(s + n - 3, ".1D");
}
#endif // DT32

#ifdef DT32   /* float32-only helpers for -resample / -confounds */
/* nt rows of six -moco -estimate parameters, or NULL after a diagnostic. */
staticx double *read_hmc(const char *fn, int nt) {
	FILE *f = fopen(fn, "r");
	double *hmc = (double *)malloc((size_t)nt * 6 * sizeof(double));
	int n = 0;
	double extra;
	if (f && hmc) {
		while (n < nt * 6 && fscanf(f, "%lf", hmc + n) == 1 && isfinite(hmc[n])) n++;
		if (n == nt * 6 && fscanf(f, "%lf", &extra) == 1) n++;   /* surplus rows: another run's file */
	}
	if (f) fclose(f);
	if (n != nt * 6) { printfx("'%s' needs exactly %d rows of 6 finite motion parameters\n", fn, nt); free(hmc); return NULL; }
	return hmc;
}

/* allineate -savemat "fixed_to_moving" as 16 row-major doubles. */
staticx int read_ftm(const char *fn, double ftm[16]) {
#ifdef HAVE_ALLINEATE
	mat44 m;
	if (al_read_affine_json(fn, &m)) return 1;
	for (int i = 0; i < 16; i++) ftm[i] = m.m[i / 4][i % 4];
	return 0;
#else
	(void)ftm;
	printfx("reading '%s' requires a build with allineate\n", fn);
	return 1;
#endif
}
#endif // DT32

#ifdef DT32
/* -vsm <map> <axis>: voxel-shift map on nim's grid (voxels), axis i|j|k; NULL map after a diagnostic. */
staticx nifti_image *read_vsm(const nifti_image *nim, const char *fn, const char *ax, int *axis) {
	*axis = (ax[0] == 'i' || ax[0] == 'x') ? 0 : (ax[0] == 'j' || ax[0] == 'y') ? 1 : (ax[0] == 'k' || ax[0] == 'z') ? 2 : -1;
	if (*axis < 0) { printfx("-vsm axis must be i, j or k (got '%s')\n", ax); return NULL; }
	nifti_image *m = nii_read_float32(fn);
	if (m && (!nii_same_grid(m, nim) || (m->nvox != m->nx * m->ny * m->nz && m->nvox != nim->nvox))) {
		printfx("-vsm '%s' is not on the input grid (3D, or 4D with one volume per frame)\n", fn);
		nifti_image_free(m);
		return NULL;
	}
	return m;
}
#endif

#ifdef DT32
/* -optcom <te_ms,te_ms,..> <echo2> [<echo3> ..]: T2*-weighted multi-echo combination (Posse 1999; tedana
   t2smap 'loglin' + 't2s' defaults). The current image is echo 1. Per voxel, T2* is the log-linear fit of the
   echoes' time means; weights TE*exp(-TE/T2*) are fixed over time, so the echoes may be combined before
   motion correction (they share each frame's head position and distortion). */
staticx int nifti_optcom(nifti_image *nim, int *pac, int argc, char *argv[]) {
	enum { MAXE = 16 };
	int ac = *pac, ne = 0, rc = 1, badte = 0;
	double te[MAXE];
	if (ac < argc)
		for (char *c = argv[ac], *e; ne < MAXE; c = e + 1) {
			te[ne] = strtod(c, &e);
			badte |= !(te[ne] > 0.0 && te[ne] <= DBL_MAX);
			ne++;
			if (*e != ',') break;
		}
	if (nii_reject_5d(nim, "-optcom")) return 1;
	if (ne < 2 || badte || ac + ne > argc) {   /* the TE list plus ne-1 echoes, all before the output name */
		printfx("-optcom requires positive finite <te_ms,te_ms,..> then one image per later echo\n");
		return 1;
	}
	ac++;
	nifti_image *ec[MAXE] = {nim};
	for (int e = 1; e < ne; e++, ac++) {
		ec[e] = nii_read_float32(argv[ac]);
		if (!ec[e] || ec[e]->nvox != nim->nvox || !nii_same_grid(ec[e], nim) || nii_reject_5d(ec[e], "-optcom")) {
			printfx("-optcom: '%s' does not match echo 1\n", argv[ac]);
			goto done;
		}
	}
	int64_t n3 = (int64_t)nim->nx * nim->ny * nim->nz, nt = nim->nvox / n3;
	float *d[MAXE];
	for (int e = 0; e < ne; e++) d[e] = (float *)ec[e]->data;
#ifdef _OPENMP
	#pragma omp parallel for
#endif
	for (int64_t v = 0; v < n3; v++) {
		double sx = 0, sy = 0, sxx = 0, sxy = 0, w[MAXE], sw = 0;
		int k = 0;
		for (int e = 0; e < ne; e++) {
			double m = 0;
			for (int64_t t = 0; t < nt; t++) m += d[e][v + t * n3];
			if (m <= 0) continue;
			double y = log(m / nt);
			sx += te[e]; sy += y; sxx += te[e] * te[e]; sxy += te[e] * y; k++;
		}
		double r2s = (k >= 2) ? -(k * sxy - sx * sy) / (k * sxx - sx * sx) : 0;
		/* ponytail: clamp T2* to [5, 500] ms instead of tedana's adaptive echo mask */
		r2s = fmin(fmax(r2s, 1.0 / 500), 1.0 / 5);
		for (int e = 0; e < ne; e++) sw += (w[e] = te[e] * exp(-te[e] * r2s));
		for (int64_t t = 0; t < nt; t++) {
			double c = 0;
			for (int e = 0; e < ne; e++) c += w[e] * d[e][v + t * n3];
			d[0][v + t * n3] = (float)(c / sw);
		}
	}
	rc = 0;
done:
	for (int e = 1; e < ne; e++)
		if (ec[e]) nifti_image_free(ec[e]);
	*pac = ac;
	return rc;
}
#endif

#ifdef DT32
/* -mp2rage <inv1> <inv2> <factor>: denoised MP2RAGE uniform image (O'Brien 2014 robust combination, as Marques'
   RobustCombination.m). The current image is the vendor UNI (Siemens 0..4095). INV1's sign comes from UNI: of the
   two INV1 roots consistent with UNI and INV2, the one nearest sign(UNI)*|INV1| is kept. beta = (factor * noise)^2,
   noise = mean INV2 on the volume's outer 8-voxel shell (air in a head FOV; Marques uses a corner block). */
staticx int nifti_mp2rage(nifti_image *nim, int *pac, int argc, char *argv[]) {
	int ac = *pac, rc = 1;
	if (ac + 2 >= argc) {
		printfx("-mp2rage requires <inv1> <inv2> <factor>\n");
		return 1;
	}
	nifti_image *i1 = nii_read_float32(argv[ac]), *i2 = nii_read_float32(argv[ac + 1]);
	double factor = atof(argv[ac + 2]);
	*pac = ac + 3;
	int64_t nx = nim->nx, ny = nim->ny, nz = nim->nz, n3 = nx * ny * nz, ns = 0;
	if (!isfinite(factor) || factor < 0) {
		printfx("-mp2rage: factor must be a finite number >= 0\n");
		goto done;
	}
	if (!i1 || !i2 || i1->nvox != n3 || i2->nvox != n3 || nim->nvox != n3 || !nii_same_grid(i1, nim) || !nii_same_grid(i2, nim)) {
		printfx("-mp2rage: UNI, INV1 and INV2 must be 3D images on one grid\n");
		goto done;
	}
	const float *a = (const float *)i1->data, *b = (const float *)i2->data;
	float *u = (float *)nim->data;
	const int64_t e = 8;
	double sum = 0;
	for (int64_t z = 0; z < nz; z++)
		for (int64_t y = 0; y < ny; y++)
			for (int64_t x = 0; x < nx; x++)
				if (x < e || y < e || z < e || x >= nx - e || y >= ny - e || z >= nz - e) {
					sum += b[x + nx * (y + ny * z)];
					ns++;
				}
	double noise = ns ? sum / ns : 0, beta = factor * noise * factor * noise;
#ifdef _OPENMP
	#pragma omp parallel for
#endif
	for (int64_t v = 0; v < n3; v++) {
		double uni = u[v] / 4095.0 - 0.5, i2v = b[v], i1v = (uni < 0 ? -1.0 : 1.0) * fabs((double)a[v]);
		if (fabs(uni) > 1e-6) {   /* uni*x^2 - i2*x + uni*i2^2 = 0 */
			double q = sqrt(fmax(i2v * i2v - 4 * uni * uni * i2v * i2v, 0.0));
			double rp = (i2v + q) / (2 * uni), rn = (i2v - q) / (2 * uni);
			i1v = fabs(i1v - rp) <= fabs(i1v - rn) ? rp : rn;
		}
		double den = i1v * i1v + i2v * i2v + 2 * beta;
		u[v] = (float)(4095.0 * ((den > 0 ? (i1v * i2v - beta) / den : 0.0) + 0.5));
	}
	printfx("-mp2rage: noise %g, beta %g\n", noise, beta);
	rc = 0;
done:
	if (i1) nifti_image_free(i1);
	if (i2) nifti_image_free(i2);
	return rc;
}
#endif

#ifdef DT32
/* -frisgo <spline|simple|runwise|lpass width>: fuzzy-ripple mitigation for dual-polarity 3D EPI, whose read polarity
   alternates every volume (port of LAYNII LN2_FRISGO, BSD-3; Huber 2021). spline/simple filter in time (spline also
   moves each volume -TR/2, to the trigger); runwise/lpass remove only the voxel's odd/even alternation (no shift).
   lpass width is the Gaussian sigma in volumes, as LN2_FRISGO uses its '-lpass FWHM' value; unlike LN2_FRISGO,
   voxels whose first two volumes are equal (zero-filled background) are corrected like any other. */
staticx int nifti_frisgo(nifti_image *nim, int *pac, int argc, char *argv[]) {
	int ac = *pac;
	if (ac >= argc) { printfx("-frisgo requires spline|simple|runwise|lpass <fwhm>\n"); return 1; }
	const char *mode = argv[ac++];
	double fwhm = 0;
	int spline = !strcmp(mode, "spline"), simple = !strcmp(mode, "simple");
	if (!strcmp(mode, "lpass")) {
		if (ac >= argc || !((fwhm = atof(argv[ac++])) > 0) || !isfinite(fwhm)) { printfx("-frisgo lpass requires a width in volumes\n"); return 1; }
	} else if (!spline && !simple && strcmp(mode, "runwise")) {
		printfx("-frisgo: unknown mode '%s'\n", mode);
		return 1;
	}
	*pac = ac;
	if (nii_reject_5d(nim, "-frisgo")) return 1;
	int64_t n3 = (int64_t)nim->nx * nim->ny * nim->nz, nt = nim->nvox / n3;
	if (nt < 4) { printfx("-frisgo requires at least 4 volumes\n"); return 1; }
	float *d = (float *)nim->data;
	int oom = 0;
#pragma omp parallel reduction(| : oom)
	{
		double *buf = (double *)malloc((size_t)nt * 3 * sizeof(double));
		if (!buf) oom = 1;
#pragma omp for
		for (int64_t v = 0; v < n3; v++) {
			if (!buf) continue;   // `continue`, never `break`: cannot branch out of a worksharing loop
			double *x = buf, *y = buf + nt, *e = y + nt;
			for (int64_t t = 0; t < nt; t++) x[t] = d[v + t * n3];
			if (spline) {   /* cubic through t-2..t+1, evaluated midway between t-1 and t */
				y[0] = 0.5 * (x[0] + x[1]);
				y[1] = 0.5 * (x[0] + x[1]);
				for (int64_t t = 2; t < nt - 2; t++) y[t] = 0.5625 * (x[t - 1] + x[t]) - 0.0625 * (x[t - 2] + x[t + 1]);
				y[nt - 1] = 0.5 * (x[nt - 1] + x[nt - 2]);
				y[nt - 2] = 0.5 * (x[nt - 2] + x[nt - 3]);
			} else if (simple) {
				y[0] = 0.5 * (x[0] + x[1]);
				y[nt - 1] = 0.5 * (x[nt - 1] + x[nt - 2]);
				for (int64_t t = 1; t < nt - 1; t++) y[t] = 0.5 * x[t] + 0.25 * (x[t - 1] + x[t + 1]);
			} else {   /* alternating error e_t = (-1)^t (x_t - neighbour mean); remove its run mean or Gaussian average */
				e[0] = x[0] - x[1];
				e[nt - 1] = x[nt - 1] - x[nt - 2];
				for (int64_t t = 1; t < nt - 1; t++) e[t] = x[t] - 0.5 * (x[t - 1] + x[t + 1]);
				for (int64_t t = 1; t < nt; t += 2) e[t] = -e[t];
				double mean = 0;
				for (int64_t t = 0; t < nt; t++) mean += e[t] / nt;
				int64_t w = (int64_t)fmin(fmax(1, 2 * fwhm), (double)nt);   /* LN2_FRISGO's window: +-2 FWHM; wider adds nothing */
				for (int64_t t = 0; t < nt; t++) {
					double err = mean;
					if (fwhm > 0) {
						double se = 0, sw = 0;
						for (int64_t j = t - w < 0 ? 0 : t - w; j <= t + w && j < nt; j++) {
							double g = exp(-0.5 * (j - t) * (j - t) / (fwhm * fwhm));
							se += g * e[j]; sw += g;
						}
						err = se / sw;
					}
					y[t] = x[t] + ((t % 2) ? 0.5 : -0.5) * err;
				}
			}
			for (int64_t t = 0; t < nt; t++) d[v + t * n3] = (float)y[t];
		}
		free(buf);
	}
	if (oom) { printfx("-frisgo: out of memory\n"); return 1; }
	return 0;
}
#endif

#ifdef DT32
/* greedy -sv displacement field: 3 components, scaled to float32 */
staticx nifti_image *read_warp(const char *fn) {
	nifti_image *w = nii_read_float32(fn);
	if (w && w->nx * w->ny * w->nz * 3 == w->nvox) return w;
	printfx("cannot read '%s' as a 3-component warp field\n", fn);
	if (w) nifti_image_free(w);
	return NULL;
}
#endif

/* -confounds <tsv> -tr s -hmc p.1D -ref boldref -brain mask [-dummy n] [-anat csf wm comb t1mask xfm.json]:
   side output (the series is untouched), so further operations must follow. */
staticx int nifti_confounds_wrap(nifti_image *nim, int *pac, int argc, char *argv[]) {
#ifdef DT32
	int ac = *pac, rc = 1;
	int nt = (nim->ndim > 3 && nim->nt > 1) ? (int)nim->nt : 1;
	confounds_opts o = {0};
	double ftm[16], *hmc = NULL;
	resample_vsm vsm = {0};
	const char *vsmf = NULL, *vsmax = NULL;
	if (ac >= argc) { printfx("-confounds requires <tsv> and options, followed by further operations\n"); return 1; }
	const char *tsv = argv[ac++], *hmcf = NULL, *matf = NULL, *bwarpf = NULL;
	while (ac < argc) {
		if (!strcmp(argv[ac], "-tr") && ac + 1 < argc) { o.tr = atof(argv[ac + 1]); ac += 2; }
		else if (!strcmp(argv[ac], "-dummy") && ac + 1 < argc) { o.dummy = atoi(argv[ac + 1]); ac += 2; }
		else if (!strcmp(argv[ac], "-hmc") && ac + 1 < argc) { hmcf = argv[ac + 1]; ac += 2; }
		else if (!strcmp(argv[ac], "-ref") && ac + 1 < argc) { o.ref = argv[ac + 1]; ac += 2; }
		else if (!strcmp(argv[ac], "-brain") && ac + 1 < argc) { o.brain = argv[ac + 1]; ac += 2; }
		else if (!strcmp(argv[ac], "-vsm") && ac + 2 < argc) { vsmf = argv[ac + 1]; vsmax = argv[ac + 2]; ac += 3; }
		else if (!strcmp(argv[ac], "-jacobian")) { vsm.jacobian = 1; ac++; }
		else if (!strcmp(argv[ac], "-bwarp") && ac + 1 < argc) { bwarpf = argv[ac + 1]; ac += 2; }
		else if (!strcmp(argv[ac], "-tsnr") && ac + 2 < argc) { o.tsnr = argv[ac + 1]; o.tsnr_json = argv[ac + 2]; ac += 3; }
		else if (!strcmp(argv[ac], "-anat") && ac + 5 < argc) {
			for (int k = 0; k < 3; k++) o.acc[k] = argv[ac + 1 + k];
			o.t1mask = argv[ac + 4];
			matf = argv[ac + 5];
			ac += 6;
		} else break;
	}
	static const char *const subopts[] = {"-tr", "-dummy", "-hmc", "-ref", "-brain", "-vsm", "-jacobian", "-bwarp",
	                                      "-tsnr", "-anat", NULL};
	if (ac == argc && subopt_as_output("-confounds", argv[argc], subopts)) return 1;
	*pac = ac;
	if (nii_reject_5d(nim, "-confounds")) return 1;
	if (!hmcf) { printfx("-confounds requires -hmc\n"); return 1; }
	if (!(hmc = read_hmc(hmcf, nt))) return 1;
	o.hmc = hmc;
	if (matf) {
		if (read_ftm(matf, ftm)) { free(hmc); return 1; }
		o.ftm = ftm;
	}
	if (vsmf) {
		if (!(vsm.map = read_vsm(nim, vsmf, vsmax, &vsm.axis))) { free(hmc); return 1; }
		o.vsm = &vsm;
	}
	if (bwarpf && !(o.bwarp = read_warp(bwarpf))) { free(hmc); if (vsm.map) nifti_image_free((nifti_image *)vsm.map); return 1; }
	rc = nii_confounds(nim, &o, tsv);
	free(hmc);
	if (vsm.map) nifti_image_free((nifti_image *)vsm.map);
	if (o.bwarp) nifti_image_free((nifti_image *)o.bwarp);
	return rc;
#else
	(void)nim; (void)pac; (void)argc; (void)argv;
	printfx("'-dt double' does not support -confounds (float32 only)\n");
	return 1;
#endif
}

/* -resample <grid> [-res mm] [-hmc p.1D] [-mat xfm.json] [-warp warp.nii.gz aff.mat] <out>: side output,
   the series is untouched.  When <out> is niimath's own trailing output name, nothing else is written. */
staticx int nifti_resample_wrap(nifti_image *nim, int *pac, int argc, char *argv[], int *no_image_out, gzModes gzMode) {
#ifdef DT32
	int ac = *pac, rc = 1;
	resample_opts o = {0};
	double ftm[16], aff[16], *hmc = NULL;
	nifti_image *grid = NULL, *warp = NULL, *bwarp = NULL;
	const char *bwarpf = NULL, *hmcf = NULL, *matf = NULL, *warpf = NULL, *afff = NULL, *vsmf = NULL, *vsmax = NULL;
	resample_vsm vsm = {0};
	if (ac >= argc) { printfx("-resample requires <grid> ... <out>\n"); return 1; }
	const char *gridf = argv[ac++];
	while (ac < argc) {
		if (!strcmp(argv[ac], "-res") && ac + 1 < argc) {
			if (!((o.res = atof(argv[ac + 1])) > 0) || !isfinite(o.res)) { printfx("-resample: -res must be a positive size in mm\n"); return 1; }
			ac += 2;
		}
		else if (!strcmp(argv[ac], "-hmc") && ac + 1 < argc) { hmcf = argv[ac + 1]; ac += 2; }
		else if (!strcmp(argv[ac], "-mat") && ac + 1 < argc) { matf = argv[ac + 1]; ac += 2; }
		else if (!strcmp(argv[ac], "-warp") && ac + 2 < argc) { warpf = argv[ac + 1]; afff = argv[ac + 2]; ac += 3; }
		else if (!strcmp(argv[ac], "-vsm") && ac + 2 < argc) { vsmf = argv[ac + 1]; vsmax = argv[ac + 2]; ac += 3; }
		else if (!strcmp(argv[ac], "-jacobian")) { vsm.jacobian = 1; ac++; }
		else if (!strcmp(argv[ac], "-bwarp") && ac + 1 < argc) { bwarpf = argv[ac + 1]; ac += 2; }
		else break;
	}
	static const char *const subopts[] = {"-res", "-hmc", "-mat", "-warp", "-vsm", "-jacobian", "-bwarp", NULL};
	if (ac == argc && subopt_as_output("-resample", argv[argc], subopts)) return 1;
	const char *out = argv[ac];   /* argv[argc] is the trailing output name (op-loop gotcha) */
	if (ac < argc && out[0] == '-') {   /* -resample can't chain: '-thr' here would become a file name */
		printfx("-resample: expected an output name, got '%s'\n", out);
		return 1;
	}
	if (ac == argc) *no_image_out = 1;
	else ac++;
	*pac = ac;
	if (nii_reject_5d(nim, "-resample")) return 1;
	int nt = (nim->ndim > 3 && nim->nt > 1) ? (int)nim->nt : 1;
	grid = nifti_image_read(gridf, 0);
	if (!grid) { printfx("-resample: cannot read grid '%s'\n", gridf); goto done; }
	o.grid = grid;
	if (hmcf) {
		if (!(hmc = read_hmc(hmcf, nt))) goto done;
		o.hmc = hmc;
	}
	if (matf) {
		if (read_ftm(matf, ftm)) goto done;
		o.ftm = ftm;
	}
	if (warpf) {
		if (!(warp = read_warp(warpf))) goto done;
		FILE *f = fopen(afff, "r");
		int n = 0;
		if (f) { while (n < 16 && fscanf(f, "%lf", aff + n) == 1 && isfinite(aff[n])) n++; fclose(f); }
		if (n != 16) { printfx("-resample: -warp needs a 4x4 affine in '%s'\n", afff); goto done; }
		o.warp = warp; o.aff = aff;
	}
	if (vsmf) {
		if (!(vsm.map = read_vsm(nim, vsmf, vsmax, &vsm.axis))) goto done;
		o.vsm = &vsm;
	}
	if (bwarpf && !(o.bwarp = bwarp = read_warp(bwarpf))) goto done;
	rc = nii_resample(nim, &o, out, gzMode);
done:
	free(hmc);
	if (vsm.map) nifti_image_free((nifti_image *)vsm.map);
	if (grid) nifti_image_free(grid);
	if (warp) nifti_image_free(warp);
	if (bwarp) nifti_image_free(bwarp);
	return rc;
#else
	(void)nim; (void)pac; (void)argc; (void)argv; (void)no_image_out; (void)gzMode;
	printfx("'-dt double' does not support -resample (float32 only)\n");
	return 1;
#endif
}

/* -moco [-ref <n|image>] [-1Dfile <path>]: rigid-body motion correction of a 4D series.
   The optional "-ref <arg>" and "-1Dfile <path>" pairs are consumed here in either order; the
   trailing positional output name is left to niimath's normal output handling. */
staticx int nifti_moco_wrap(nifti_image *nim, int *pac, int argc, char *argv[],
                            const char *fout, int *no_image_out) {
#ifdef DT32
	int ac = *pac;
	const char *par = NULL, *ref_file = NULL;
	int ref_vol = 0, seen_par = 0, seen_ref = 0, rel = 0, est = 0;
	while (ac < argc) {
		if (!strcmp(argv[ac], "-estimate")) {
			est = 1;
			ac += 1;
			continue;
		}
		if (!strcmp(argv[ac], "-relative")) {
			/* A FLAG, not a path: -relative produces no image, so the trailing positional that
			   niimath would otherwise write the corrected series to is its parameter file. */
			if (rel) {
				printfx("-moco -relative given more than once\n");
				return 1;
			}
			rel = 1;
			ac += 1;
			continue;
		}
		if (!strcmp(argv[ac], "-1Dfile")) {
			if (seen_par) {
				printfx("-moco -1Dfile given more than once\n");
				return 1;
			}
			if (ac + 1 >= argc) {
				printfx("-moco -1Dfile requires a filename\n");
				return 1;
			}
			par = argv[ac + 1];
			if (moco_not_1d(par)) {
				printfx("-moco -1Dfile requires a filename ending in '.1D'\n");
				return 1;
			}
			seen_par = 1;
			ac += 2;
			continue;
		}
		if (!strcmp(argv[ac], "-ref")) {
			if (seen_ref) {
				printfx("-moco -ref given more than once\n");
				return 1;
			}
			if (ac + 1 >= argc) {
				printfx("-moco -ref requires a volume number or a reference image\n");
				return 1;
			}
			const char *a = argv[ac + 1];
			int isnum = moco_volume_index(a, &ref_vol);   /* range against nt: checked in nii_moco */
			if (isnum < 0) {
				printfx("-moco -ref '%s' is not a usable volume number\n", a);
				return 1;
			}
			if (!isnum) ref_file = a;
			seen_ref = 1;
			ac += 2;
			continue;
		}
		break;
	}
	static const char *const subopts[] = {"-relative", "-ref", "-1Dfile", "-estimate", NULL};
	if (ac == argc && subopt_as_output("-moco", argv[argc], subopts)) return 1;
	*pac = ac;
	/* -relative registers each volume onto its PREDECESSOR, so the options that presuppose a base
	   are rejected rather than ignored, and it must be the LAST operation: nothing is written
	   afterwards, so a later op is wasted work and a later -save would defeat the no-image contract. */
	if (rel) {
		if (est) {
			printfx("-moco -relative and -estimate are mutually exclusive (predecessor vs reference parameters)\n");
			return 1;
		}
		if (ac != argc) {
			printfx("-moco -relative writes no image, so it must be the last operation (found '%s' after it)\n", argv[ac]);
			return 1;
		}
		if (seen_ref) {
			printfx("-moco -relative registers each volume onto the previous one, so -ref does not apply\n");
			return 1;
		}
		if (par) {
			printfx("-moco -relative does not perform the reference-based fit that -1Dfile reports; "
			        "run them as two separate -moco commands if you want both\n");
			return 1;
		}
		/* The trailing name is the parameter file and no image is written; the .1D suffix means a
		   user who typed an image name by mistake is told rather than handed a .1D called out.nii.gz. */
		if (moco_not_1d(fout)) {
			printfx("-moco -relative measures motion and writes no image, so the output name is its "
			        "parameter file and must end in '.1D' (got '%s')\n", fout ? fout : "");
			return 1;
		}
		*no_image_out = 1;   /* suppress the image write for the whole run */
		return nii_moco_relative(nim, fout);
	}
	/* Header-only rejection of an oversized reference, before its payload is read. */
	if (ref_file && nii_reject_oversize_aux(ref_file, "moco reference")) return 1;
	/* -estimate mirrors -relative: no image, so the trailing name is the parameter file. */
	if (est) {
		if (par || ac != argc || moco_not_1d(fout)) {
			printfx("-moco -estimate must be the last operation, without -relative or -1Dfile; its output "
			        "name is the parameter file and must end in '.1D'\n");
			return 1;
		}
		*no_image_out = 1;
		return nii_moco(nim, fout, ref_vol, ref_file, 1);
	}
	return nii_moco(nim, par, ref_vol, ref_file, 0);
#else
	(void)nim; (void)pac; (void)argc; (void)argv; (void)fout; (void)no_image_out;
	printfx("'-dt double' does not support -moco (motion correction is float32 only)\n");
	return 1;
#endif
}
#endif // HAVE_MOCO

#ifdef HAVE_STC
/* -stc --slicetiming <list|@file> [-tzero <seconds>]: slice-time correction.

   The option group is frozen: it MUST start with "--slicetiming" (case-sensitive) and may be
   followed by at most one "-tzero". Anything else ends the group and returns to niimath's
   normal chain parsing, so a mistyped option fails before any computation rather than being
   silently ignored. */
#ifdef DT32
/* Bounds. A slice-timing list longer than this is a malformed argument, not a real slice count,
   and a bigger "@file" is almost always a NIfTI handed over by mistake. */
#define STC_MAX_TIMES 65536
#define STC_MAX_FILE (4u << 20)

staticx int stc_is_space(int c) {
	return c == ' ' || c == '\t' || c == '\r' || c == '\n' || c == '\f' || c == '\v';
}

/* Scan a NUL-terminated buffer of slice times.  ONE scanner for both accepted forms, because two
   loops for one job drift: the earlier pair had already grown two different finiteness checks.
   `strict` selects the command-line form -- comma-separated, exactly one number per field, ASCII
   whitespace allowed around it, no empty fields and no trailing junk.  Otherwise the AFNI "@file"
   form is accepted: whitespace or commas separate, and '#' comments run to end of line.
   With `out == NULL` this only counts, which is how the caller sizes one exact allocation. */
staticx int stc_scan(const char *text, int strict, const char *who, double *out, int *nout) {
	int n = 0;
	const char *p = text;
	for (;;) {
		if (strict) {
			while (stc_is_space((unsigned char)*p)) p++;
		} else {
			while (*p) {
				if (*p == '#') { while (*p && *p != '\n') p++; }
				else if (stc_is_space((unsigned char)*p) || *p == ',') p++;
				else break;
			}
			if (!*p) break;
		}
		char *endp = NULL;
		double d = strtod(p, &endp);
		if (endp == p) {
			printfx("-stc --slicetiming: %s has an empty or unparsable value at '%.24s'\n", who, p);
			return 1;
		}
		if (!(d >= -DBL_MAX && d <= DBL_MAX)) {
			printfx("-stc --slicetiming: %s has a value that is not finite ('%.24s')\n", who, p);
			return 1;
		}
		if (n >= STC_MAX_TIMES) {
			printfx("-stc --slicetiming: %s has more than %d values\n", who, STC_MAX_TIMES);
			return 1;
		}
		if (out) out[n] = d;
		n++;
		p = endp;
		if (strict) {
			while (stc_is_space((unsigned char)*p)) p++;
			if (*p == '\0') break;
			if (*p != ',') {
				printfx("-stc --slicetiming: unexpected text at '%.24s'\n", p);
				return 1;
			}
			p++;
		} else if (*p && *p != '#' && !stc_is_space((unsigned char)*p) && *p != ',') {
			printfx("-stc --slicetiming: unexpected text at '%.24s'\n", p);
			return 1;
		}
	}
	if (n == 0) {
		printfx("-stc --slicetiming: %s holds no values\n", who);
		return 1;
	}
	*nout = n;
	return 0;
}

/* Count, allocate exactly, then fill. */
staticx int stc_parse_text(const char *text, int strict, const char *who,
                           double **out, int *nout) {
	int n = 0;
	if (stc_scan(text, strict, who, NULL, &n)) return 1;
	double *v = (double *)malloc((size_t)n * sizeof(double));
	if (!v) {
		printfx("-stc: out of memory\n");
		return 1;
	}
	int n2 = 0;
	if (stc_scan(text, strict, who, v, &n2) || n2 != n) {   /* n2 != n cannot happen; fail closed */
		free(v);
		return 1;
	}
	*out = v;
	*nout = n;
	return 0;
}

/* AFNI-style "@file". Sized from the file itself rather than always allocating the 4 MiB cap,
   mirroring al_read_affine_json() earlier in this file. */
staticx int stc_parse_file(const char *path, double **out, int *nout) {
	FILE *f = fopen(path, "rb");
	if (!f) {
		printfx("-stc --slicetiming: cannot open '%s'\n", path);
		return 1;
	}
	/* Size the read from the file when we can, but NEVER require it: seeking fails on a FIFO,
	   /dev/stdin and shell process substitution ("@<(stc_slicetiming.py ...)"), which are all
	   reasonable ways to hand over a timing list. So the length is only a starting hint and the
	   buffer grows to whatever actually arrives, capped at STC_MAX_FILE. */
	size_t cap = 8192;
	if (fseek(f, 0, SEEK_END) == 0) {
		long len = ftell(f);
		if (len > 0 && (unsigned long)len <= (unsigned long)STC_MAX_FILE) cap = (size_t)len;
		if (fseek(f, 0, SEEK_SET) != 0) {
			fclose(f);
			printfx("-stc --slicetiming: cannot rewind '%s'\n", path);
			return 1;
		}
	}
	char *buf = (char *)malloc(cap + 1);
	if (!buf) {
		fclose(f);
		printfx("-stc: out of memory\n");
		return 1;
	}
	size_t got = 0;
	int bad = 0, over = 0;
	for (;;) {
		got += fread(buf + got, 1, cap - got, f);
		if (got < cap || feof(f)) break;
		if (cap >= STC_MAX_FILE) { over = 1; break; }
		size_t ncap = (cap > STC_MAX_FILE / 2) ? (size_t)STC_MAX_FILE : cap * 2;
		char *nb = (char *)realloc(buf, ncap + 1);
		if (!nb) {
			free(buf);
			fclose(f);
			printfx("-stc: out of memory\n");
			return 1;
		}
		buf = nb;
		cap = ncap;
	}
	bad = ferror(f);
	fclose(f);
	if (over) {
		printfx("-stc --slicetiming: '%s' is larger than %u bytes\n", path, (unsigned)STC_MAX_FILE);
		free(buf);
		return 1;
	}
	buf[got] = '\0';
	/* An embedded NUL means this is not the text file the user meant to name. */
	if (bad || strlen(buf) != got) {
		printfx("-stc --slicetiming: cannot read '%s'%s\n", path,
		        bad ? "" : " (not a text file)");
		free(buf);
		return 1;
	}
	int rc = stc_parse_text(buf, 0, path, out, nout);
	free(buf);
	return rc;
}
#endif // DT32

staticx int nifti_stc_wrap(nifti_image *nim, int *pac, int argc, char *argv[]) {
#ifdef DT32
	int ac = *pac;
	if (ac >= argc || strcmp(argv[ac], "--slicetiming")) {
		printfx("-stc requires '--slicetiming <t0,t1,...|@file>'\n");
		return 1;
	}
	if (ac + 1 >= argc) {
		printfx("-stc --slicetiming requires a comma-separated list of seconds or '@file'\n");
		return 1;
	}
	const char *spec = argv[ac + 1];
	ac += 2;
	double *times = NULL;
	int ntimes = 0;
	int rc = (spec[0] == '@') ? stc_parse_file(spec + 1, &times, &ntimes)
	                          : stc_parse_text(spec, 1, "--slicetiming", &times, &ntimes);
	if (rc) return 1;
	int have_tzero = 0;
	double tzero = 0.0;
	if (ac < argc && !strcmp(argv[ac], "-tzero")) {
		if (ac + 1 >= argc) {
			printfx("-stc -tzero requires a time in seconds\n");
			free(times);
			return 1;
		}
		char *end = NULL;
		tzero = strtod(argv[ac + 1], &end);
		if (end == argv[ac + 1] || *end != '\0' || !(tzero >= -DBL_MAX && tzero <= DBL_MAX)) {
			printfx("-stc -tzero: '%s' is not a finite number of seconds\n", argv[ac + 1]);
			free(times);
			return 1;
		}
		have_tzero = 1;
		ac += 2;
	}
	*pac = ac;
	rc = nii_stc(nim, times, ntimes, have_tzero, tzero);
	free(times);
	return rc;
#else
	(void)nim;
	int ac = *pac;
	if (ac + 1 < argc && !strcmp(argv[ac], "--slicetiming")) ac += 2;
	if (ac + 1 < argc && !strcmp(argv[ac], "-tzero")) ac += 2;
	*pac = ac;
	printfx("'-dt double' does not support -stc (slice-time correction is float32 only)\n");
	return 1;
#endif
}
#endif // HAVE_STC

#ifdef HAVE_CALC
/* -calc <expr> [-in <file> ...] [-ignore_nan] [-propagate_nan] [-zero] [-illegal_value <val>]:
 * Evaluate a minccalc-style expression on the current working image (A[0]) plus optional -in
 * operands (A[1], A[2], ...). Supported in both -dt float and -dt double.
 * '-nan' and '-seed' are intentionally NOT -calc sub-options because both are existing niimath
 * pipeline ops (illegal_value already defaults to NaN, and -calc inherits the pipeline's current
 * -seed value via `rand_seed`). */
staticx int nifti_calc_wrap(nifti_image *nim, int *pac, int argc, char *argv[], uint64_t rand_seed) {
	int ac = *pac;
	const char **extra_files = NULL;
	size_t n_extra = 0, cap_extra = 0;
	nifti_image **extra_imgs = NULL;
	size_t n_loaded = 0;
	int rc = 1;

	if (ac >= argc) {
		printfx("-calc requires an expression argument\n");
		goto cleanup;
	}
	const char *expr = argv[ac++];

	calc_eval_opts_t opts;
	calc_eval_opts_init(&opts);
	opts.rand_seed = rand_seed;

	while (ac < argc) {
		if (!strcmp(argv[ac], "-in")) {
			if (ac + 1 >= argc) {
				printfx("-calc -in requires a filename before the output name\n");
				goto cleanup;
			}
			const char *fn = argv[ac + 1];
			if (!strcmp(fn, "-")) {
				printfx("-calc -in does not support stdin ('-'); give an image file\n");
				goto cleanup;
			}
			if (n_extra >= cap_extra) {
				size_t new_cap = (cap_extra == 0) ? 8 : cap_extra * 2;
				size_t bytes = 0;
				if (new_cap < cap_extra || nii_mul_size(new_cap, sizeof(const char *), &bytes)) {
					printfx("-calc: out of memory\n");
					goto cleanup;
				}
				const char **nf = (const char **)realloc(extra_files, bytes);
				if (!nf) {
					printfx("-calc: out of memory\n");
					goto cleanup;
				}
				extra_files = nf;
				cap_extra = new_cap;
			}
			extra_files[n_extra++] = fn;
			ac += 2;
		} else if (!strcmp(argv[ac], "-ignore_nan")) {
			opts.propagate_nan = 0;
			ac += 1;
		} else if (!strcmp(argv[ac], "-propagate_nan")) {
			opts.propagate_nan = 1;
			ac += 1;
		} else if (!strcmp(argv[ac], "-zero")) {
			opts.illegal_value = 0.0;
			ac += 1;
		} else if (!strcmp(argv[ac], "-illegal_value")) {
			if (ac + 1 >= argc) {
				printfx("-calc -illegal_value requires a value before the output name\n");
				goto cleanup;
			}
			const char *s = argv[ac + 1];
			if (!s || !*s || isspace((unsigned char)s[0])) {
				printfx("-calc: invalid -illegal_value '%s'\n", s ? s : "");
				goto cleanup;
			}
			if ((s[0] == 'n' || s[0] == 'N') &&
			    (s[1] == 'a' || s[1] == 'A') &&
			    (s[2] == 'n' || s[2] == 'N') &&
			    s[3] == '\0') {
				opts.illegal_value = calc_expr_nan();
			} else {
				char *end = NULL;
				double v = strtod(s, &end);
				if (end == s || *end != '\0' || !calc_expr_isfinite(v)) {
					printfx("-calc: invalid -illegal_value '%s'\n", s);
					goto cleanup;
				}
				opts.illegal_value = v;
			}
			ac += 2;
		} else {
			break;
		}
	}

	static const char *const subopts[] = {
		"-in", "-ignore_nan", "-propagate_nan", "-zero", "-illegal_value", NULL
	};
	if (ac == argc && subopt_as_output("-calc", argv[argc], subopts))
		goto cleanup;
	*pac = ac;

	if (n_extra > (size_t)(INT_MAX - 1)) {
		printfx("-calc: too many -in images\n");
		goto cleanup;
	}
	if (n_extra > 0) {
		extra_imgs = (nifti_image **)calloc(n_extra, sizeof(nifti_image *));
		if (!extra_imgs) {
			printfx("-calc: out of memory\n");
			goto cleanup;
		}
		for (size_t k = 0; k < n_extra; k++) {
			const char *fn = extra_files[k];
			if (nii_admit_file_before_load(fn, "-calc", 0))
				goto cleanup;
			nifti_image *im = nifti_image_read(fn, 1);
			if (!im) {
				printfx("** failed to read NIfTI image from '%s'\n", fn);
				goto cleanup;
			}
			extra_imgs[k] = im;
			n_loaded = k + 1;
			if (nii_admit_image_for_op(im, "-calc", 0, fn))
				goto cleanup;
		}
	}

#ifdef DT32
	rc = nifti_calc_f32(nim, expr, (nifti_image *const *)extra_imgs, (int)n_extra,
	                    &opts, CALC_DEFAULT_EVAL_WIDTH);
#else
	rc = nifti_calc_f64(nim, expr, (nifti_image *const *)extra_imgs, (int)n_extra,
	                    &opts, CALC_DEFAULT_EVAL_WIDTH);
#endif

cleanup:
	if (extra_imgs) {
		for (size_t k = 0; k < n_loaded; k++)
			nifti_image_free(extra_imgs[k]);
		free(extra_imgs);
	}
	free(extra_files);
	return rc;
}
#endif /* HAVE_CALC */

/* Huge-image (> INT_MAX voxel) support, issue #67. The core calculator ops below are
   nvox_t-clean (see core.h). Any op NOT in this EXACT list keeps int-sized indexing, so a
   huge image is rejected before that op runs rather than silently corrupted (fail-closed,
   plan D4). The gate is applied per-op at the TOP of the dispatch loop against the CURRENT
   image size (nii_admit_current_op) — NOT a one-time argv pre-scan — because -restart, an
   image-image binary that adopts a huge 4D operand, and RGB expansion can grow the working
   image past INT_MAX after startup. Exact strcmp membership (not a substring/dash heuristic)
   means a disguised token like "x-otsu" or "---otsu" can never be mistaken for a safe op.
   To add an op here, first make its kernel nvox_t-safe AND add a test/huge_smoke.py case.
   -Tstd/-Tmedian/-Tperc/-Tar1 remain EXCLUDED pending a dedicated huge-image regression; their
   scratch is now one buffer per actual worker. -p/-gz/-odt are execution/output modifiers; the
   core.c datatype-conversion loops are pointer-size safe. */
static const char *const kHugeSafeOps[] = {
	"-add", "-sub", "-mul", "-div", "-rem", "-mod", "-mas",
	"-thr", "-uthr", "-thrp", "-thrP", "-uthrp", "-uthrP", "-clamp", "-uclamp",
	"-max", "-min", "-inm", "-ing", "-power", "-s", "-ero", "-seed",
	"-exp", "-log", "-floor", "-round", "-ceil", "-trunc",
	"-sin", "-cos", "-tan", "-asin", "-acos", "-atan",
	"-sqr", "-sqrt", "-recip", "-abs", "-bin", "-binv",
	"-nan", "-nanm", "-rand", "-randn", "-range",
	"-ztop", "-ztopc", "-ptoz", "-ptozc",
	"-Tmean", "-Tmax", "-Tmaxn", "-Tmin", "-Tsum",
#ifdef HAVE_CALC
	"-calc",
#endif
	"-p", "-gz", "-odt",
};

// Exact-match membership: is this operator token huge-image capable?
static int nii_op_is_huge_safe(const char *tok) {
	if (!tok)
		return 0;
	for (size_t j = 0; j < sizeof(kHugeSafeOps) / sizeof(kHugeSafeOps[0]); j++)
		if (!strcmp(tok, kHugeSafeOps[j]))
			return 1;
	return 0;
}

/* One admission policy for loaded working images, file headers, and auxiliary operands.
   `op == NULL` denotes pure I/O/conversion: wide-safe on native int64, never on FORCE_INT32_MAX.
   `expands_rgb` checks the effective scalar count before RGB/RGBA datatype conversion allocates
   its x3/x4 representation. */
static int nii_admit_image_for_op(const nifti_image *nim, const char *op, int expands_rgb,
								  const char *name) {
	uint64_t nxyz = 0;
	nii_nvox_class cls = nii_nvox_classify(nim, &nxyz);
	if (cls == NII_NVOX_INVALID) {
		printfx("** %s has invalid or unsupported voxel dimensions\n", name ? name : "working image");
		return 1;
	}
	uint64_t comp = 1;
	if (expands_rgb && nim->datatype == DT_RGB24)
		comp = 3;
	else if (expands_rgb && nim->datatype == DT_RGBA32)
		comp = 4;
	uint64_t total = (uint64_t)nim->nvox;
	int expandedOverflow = total > UINT64_MAX / comp;
	uint64_t effectiveTotal = expandedOverflow ? UINT64_MAX : total * comp;
	int huge = cls == NII_NVOX_HUGE || nxyz > (uint64_t)INT_MAX ||
	           expandedOverflow || effectiveTotal > (uint64_t)INT_MAX;
	if (!huge)
		return 0;
#ifdef FORCE_INT32_MAX
	printfx("** %s exceeds the supported INT_MAX computation limit\n", name ? name : "working image");
	return 1;
#else
	if (op && !nii_op_is_huge_safe(op)) {
		printfx("** operation '%s' is not huge-image capable (%s has > INT_MAX voxels)\n",
		        op, name ? name : "working image");
		return 1;
	}
	return 0;
#endif
}

/* Per-operation state gate. */
static int nii_admit_current_op(const nifti_image *nim, const char *op) {
	return nii_admit_image_for_op(nim, op, 0, "working image");
}

/* zstd header inspection is NOT bounded — the backend decompresses the whole frame to a temp
   file on open (nifti_io.c), so a .nii.zst cannot be preflighted allocation-free. Such inputs
   skip the pre-load admission and fall through to the post-load per-op gate. */
static int nii_is_zst_name(const char *fn) {
	if (!fn)
		return 0;
	size_t n = strlen(fn);
	return (n >= 4) && (!strcmp(fn + n - 4, ".zst") || !strcmp(fn + n - 4, ".ZST"));
}

/* Unified allocation-free admission for a file-backed image BEFORE its payload is read (finding
   3: one model for every valid CLI path). `first_op` is the first EXECUTABLE operator token, or
   NULL for a pass-through / conversion-only command (both are wide-safe I/O + datatype-convert
   paths under int64, but unaddressable under FORCE_INT32_MAX). `expands_rgb` accounts for the
   RGB/RGBA->scalar expansion (x3/x4) that datatype conversion performs, so a packed image at or
   below INT_MAX that expands above it is rejected before allocating gigabytes (pass-through does
   NOT convert, so it passes 0). Returns 0 to load, 1 to reject (message printed). stdin and .zst
   are skipped (the post-load per-op gate covers them). */
static int nii_admit_file_before_load(const char *fin, const char *first_op, int expands_rgb) {
	if (!fin || !strcmp(fin, "-") || nii_is_zst_name(fin))
		return 0;
	nifti_image *hdr = nifti_image_read(fin, 0);
	if (!hdr) {
		printfx("** failed to read NIfTI header from '%s'\n", fin);
		return 1;
	}
	int reject = nii_admit_image_for_op(hdr, first_op, expands_rgb, fin);
	nifti_image_free(hdr);
	return reject;
}

/* Header-only rejection of an oversized (> INT_MAX voxel) or malformed AUXILIARY image before its
   payload is read. int-indexed consumers (reslice/mask, registration base, deface template/mask,
   bitmap overlay) require an INT_MAX-safe image; checking the header first avoids allocating or
   decompressing gigabytes only to reject afterwards (finding 2). stdin/.zst skip (their post-load
   validation remains). ACCEPTED LIMITATION: a `.nii.zst` aux is NOT header-preflighted here —
   `nii_is_zst_name` returns early because the zstd reader has no bounded header-only path (it
   decompresses the whole frame), so a huge/malformed zstd aux is still caught only post-load
   (after `coreg_fast_estimate`/etc. reject its dims), which can transiently allocate its declared
   expanded size. This matches the primary-image `.nii.zst` behavior (see the Huge image section)
   and is bounded once, in the zstd/header reader, if streaming header preflight is added — do NOT
   add per-op zstd guards. Returns 0 to proceed, 1 to reject (message printed). */
static int nii_reject_oversize_aux(const char *fin, const char *label) {
	if (!fin || !strcmp(fin, "-") || nii_is_zst_name(fin))
		return 0;
	nifti_image *hdr = nifti_image_read(fin, 0);
	if (!hdr) {
		printfx("** failed to read NIfTI header from '%s'\n", fin);
		return 1;
	}
	int tmp;
	int bad = (nii_nvox3d_int(hdr, &tmp) != 0); // rejects > INT_MAX total or 3D, or invalid dims
	nifti_image_free(hdr);
	if (bad)
		printfx("** %s '%s' exceeds the supported INT_MAX size or has invalid dimensions\n", label, fin);
	return bad;
}

#ifdef DT32
int main32(int argc, char *argv[]) {
#else
int main64(int argc, char *argv[]) {
#endif
	char *fin = NULL, *fout = NULL;
	// fslmaths in.nii out.nii changes datatype to flt, here we retain (similar to earlier versions of fslmaths)
	// fslmsths in.nii -rem 10 out.nii uses integer modulus not fmod
	// fslmaths robust range not fully described, this emulation is close
	// fslmaths ing/inm are listed as "unary" but should be listed as binary
	if (argc < 3) {
#ifndef __EMSCRIPTEN__
		printfx("Fatal: show_help shown by wrapper function\n");
		exit(1);
#else
		// n.b. creating web worker seems to run "main" with no parameters
		//"Too few arguments for WASM\n");
		exit(1);
#endif
	}
	gzModes gzMode = GZ_ENVIRONMENT;
	int dtCalc = DT_FLOAT32; // data type for calculation
	int dtOut = DT_FLOAT32;	 // data type for calculation
	int ac = 1;
	// '-dt' sets datatype for calculations
	if (!strcmp(argv[ac], "-dt")) {
		if (!strcmp(argv[ac + 1], "double")) {
			dtCalc = DT_FLOAT64;
		} else if (strcmp(argv[ac + 1], "float")) {
			printfx("'-dt' error: only float or double calculations supported\n");
			return 1;
		}
		ac += 2;
		if (argc < (ac + 2))
			return 1; // insufficient arguments remain
	}
	// special case: pass through
	//  no calculation, simple pass through copy, e.g. "niimaths in.nii out.nii.gz"
	//  note fslmaths would save as flt type... but lossless conversion in native format is faster
	//  note here we use nifti_image_read not nifti_image_read2 to preserve cal_min, cal_max
	if (ac + 2 == argc) {
		fin = argv[ac]; // no string copy, just pointer assignment
		ac++;
		/* Pass-through is pure I/O (int64-safe) so a huge copy is fine under int64, but a
		   FORCE_INT32_MAX build cannot address the payload — reject it header-only. No RGB
		   expansion here (the packed bytes are copied verbatim, no datatype conversion). */
		if (nii_admit_file_before_load(fin, NULL, 0))
			return 2;
		nifti_image *nim = nifti_image_read(fin, 1);
		if (!nim) {
			printfx("** failed to read NIfTI image from '%s'\n", fin);
			return 2;
		}
		/* stdin/zstd skip bounded preflight; enforce the FORCE/geometry contract after load even
		   though pass-through has no operation-loop iteration. */
		if (nii_admit_image_for_op(nim, NULL, 0, fin)) {
			nifti_image_free(nim);
			return 2;
		}
		fout = argv[ac]; // no string copy, just pointer assignment
		ac++;
		if (nifti_set_filenames(nim, fout, 0, 1)) {
			nifti_image_free(nim);
			return 1;
		}
		int prc = nifti_save(nim, "", gzMode); // propagate a failed write
		nifti_image_free(nim);
		return prc;
	} // end pass through
	// next argument is input file
	fin = argv[ac]; // no string copy, just pointer assignment
	ac++;
	/* Determine the first EXECUTABLE operator so the pre-load admission gates on the real op,
	   not the output pathname or a trailing -odt (finding 3a). Conversion-only (input, output,
	   optional trailing '-odt <type>') has no executable op -> first_op = NULL, which is
	   wide-safe under int64 and rejected only under FORCE_INT32_MAX. */
	const char *first_op = NULL;
	{
		int ops_end = argc;
		if (ops_end >= 2 && !strcmp(argv[ops_end - 2], "-odt"))
			ops_end -= 2;      // strip trailing '-odt <type>'
		ops_end -= 1;          // strip output filename
		if (ac < ops_end)
			first_op = argv[ac];
	}
	/* Reject before allocating the payload when a huge image's first op cannot handle it; the
	   RGB/RGBA effective scalar count is accounted for (datatype conversion runs below). stdin
	   and .zst fall through to the post-load per-op gate. */
	if (nii_admit_file_before_load(fin, first_op, 1))
		return 2;
	// clock_t startTime = clock();
	nifti_image *nim = nifti_image_read2(fin, 1);
	if (!nim) {
		printfx("** failed to read NIfTI image from '%s'\n", fin);
		return 2;
	}
	/* Required for stdin/zstd (which skip preflight), and harmless as a TOCTOU recheck for files.
	   Check RGB/RGBA's effective scalar count before datatype conversion allocates it. */
	if (nii_admit_image_for_op(nim, first_op, 1, fin)) {
		nifti_image_free(nim);
		return 2;
	}
	// printf("read time: %ld ms\n", timediff(startTime, clock()));
	in_hdr ihdr = set_input_hdr(nim);
	// Stored datatype of the dataset that currently owns the working voxels. Most operations
	// mutate that dataset in place, so its storage contract remains the input's; -restart is
	// the exception and updates this when it adopts a replacement image.
	int current_in_datatype = ihdr.datatype;
	(void)current_in_datatype;   // only -skullstrip reads it, and that is off by default
	// check for "-odt" must be last couplet
	int odtScaled = 0;   // "-odt char+" etc: integer output with scl_slope/scl_inter chosen to keep the data range
	if (!strcmp(argv[argc - 2], "-odt")) {
		size_t odtLen = strlen(argv[argc - 1]);
		if (odtLen > 1 && argv[argc - 1][odtLen - 1] == '+') {
			odtScaled = 1;
			argv[argc - 1][odtLen - 1] = '\0';
		}
		if (!strcmp(argv[argc - 1], "double")) {
			dtOut = DT_FLOAT64;
		} else if (!strcmp(argv[argc - 1], "float")) {
			dtOut = DT_FLOAT32;
		} else if (!strcmp(argv[argc - 1], "flt")) {
			dtOut = DT_FLOAT32;
		} else if (!strcmp(argv[argc - 1], "int")) {
			dtOut = DT_INT32;
		} else if (!strcmp(argv[argc - 1], "short")) {
			dtOut = DT_INT16;
		} else if (!strcmp(argv[argc - 1], "ushort")) {
			dtOut = DT_UINT16;
		} else if (!strcmp(argv[argc - 1], "char")) {
			dtOut = DT_UINT8;
		} else if (!strcmp(argv[argc - 1], "rgba")) {
			dtOut = DT_RGBA32;
		} else if (!strcmp(argv[argc - 1], "rgb")) {
			dtOut = DT_RGB;
		} else if (!strcmp(argv[argc - 1], "input_force")) {
				dtOut = nim->datatype;
		} else if (!strcmp(argv[argc - 1], "input")) {
			if ((nim->scl_slope != 1.0) || (nim->scl_inter != 0.0)) {
				printfx("ignoring '-odt input' because input image uses scaling (slope = %g, intercept = %g); use '-odt input_force' to override this behavior\n", nim->scl_slope, nim->scl_inter);
			} else
				dtOut = nim->datatype; // ihdr.datatype; //!
		} else {
			printfx("Error: Unknown datatype '%s' - Possible datatypes are: char short ushort int float double input\n", argv[argc - 1]);
			nifti_image_free(nim);
			return 2;
		}
		if (odtScaled && dtOut != DT_UINT8 && dtOut != DT_INT16 && dtOut != DT_UINT16 && dtOut != DT_INT32) {
			printfx("Error: the '+' (range-preserving scaling) suffix applies to integer datatypes only: char+ short+ ushort+ int+\n");
			nifti_image_free(nim);
			return 2;
		}
		argc = argc - 2;
	} // odt
	// convert data to calculation type (-dt)
	if (nifti_image_change_datatype(nim, dtCalc, &ihdr) != 0) {
		nifti_image_free(nim);
		return 1;
	}
	if (nii_admit_image_for_op(nim, first_op, 0, fin)) {
		nifti_image_free(nim);
		return 2;
	}
	// check output filename, e.g does file exist
	fout = argv[argc - 1]; // no string copy, just pointer assignment
	if (nifti_set_filenames(nim, fout, 0, 1)) {
		nifti_image_free(nim);
		return 1;
	}
	argc = argc - 1;
#if defined(_OPENMP)
	const int maxNumThreads = omp_get_max_threads();
#endif

	// read operations
	/* -romeo's phase rescale re-reads the UNSCALED input file, so it is only well defined before
	   any image-MUTATING operation. Pointer-comparing against `first_op` was wrong: -p/-gz/-odt
	   are execution/output modifiers that leave the voxels untouched, yet they became first_op
	   and wrongly disqualified the rescale (reproduced with `-gz 0` before -romeo). */
	int nmutating = 0;
	int no_image_out = 0;   /* set by an op whose product is a sidecar, not an image (-moco -relative) */
#ifdef HAVE_CALC
	uint64_t calc_rand_seed = 1ULL; /* matches calc_eval_opts_init(); updated by pipeline -seed */
#endif
	int nkernel = 0; // number of voxels in kernel
	int *kernel = NULL; // default 3x3x3 kernel is created lazily by the first kernel op
	char *end = NULL;
	int ok = 0;
	while (ac < argc) {
		/* Fail-closed huge-image admission, re-checked EVERY iteration against the current
		   working image (argv[ac] is always an operator/modifier token here). Closes the
		   post-startup transitions — -restart, an image-image binary that adopts a huge 4D
		   operand, and RGB expansion. Exit 2 (the huge-reject code), consistent with the
		   startup gate, not the generic exit-1 fail path. */
		if (nii_admit_current_op(nim, argv[ac])) {
			nifti_image_free(nim);
			if (kernel != NULL)
				free(kernel);
			return 2;
		}
		int op_is_first = (nmutating == 0);
		/* Tokens that leave the VOXELS untouched: threading, output format/datatype, kernel
		   scratch setup, the RNG seed, and writing an intermediate copy. None of them may
		   disqualify -romeo's raw-phase rescale. */
		if (strcmp(argv[ac], "-p") && strcmp(argv[ac], "-gz") && strcmp(argv[ac], "-odt") &&
			strcmp(argv[ac], "-kernel") && strcmp(argv[ac], "-seed") && strcmp(argv[ac], "-save"))
			nmutating++;
		enum eOp op = unknown;
		if (!strcmp(argv[ac], "-add"))
			op = add;
		if (!strcmp(argv[ac], "-sub"))
			op = sub;
		if (!strcmp(argv[ac], "-mul"))
			op = mul;
		if (!strcmp(argv[ac], "-div"))
			op = divX;
		if (!strcmp(argv[ac], "-rem"))
			op = rem;
		if (!strcmp(argv[ac], "-mod"))
			op = mod;
		if (!strcmp(argv[ac], "-mas"))
			op = mas;
		if (!strcmp(argv[ac], "-thr"))
			op = thr;
		if (!strcmp(argv[ac], "-thrp"))
			op = thrp;
		if (!strcmp(argv[ac], "-thrP"))
			op = thrP;
		if (!strcmp(argv[ac], "-uthr"))
			op = uthr;
		if (!strcmp(argv[ac], "-uthrp"))
			op = uthrp;
		if (!strcmp(argv[ac], "-uthrP"))
			op = uthrP;
		if (!strcmp(argv[ac], "-clamp"))
			op = clamp;
		if (!strcmp(argv[ac], "-uclamp"))
			op = uclamp;
		if (!strcmp(argv[ac], "-max"))
			op = max;
		if (!strcmp(argv[ac], "-min"))
			op = min;
		if (!strcmp(argv[ac], "-max"))
			op = max;
		// if ( ! strcmp(argv[ac], "-addtozero") ) op = addtozero; //variation of mas
		// if ( ! strcmp(argv[ac], "-overadd") ) op = overadd; //variation of mas
		if (!strcmp(argv[ac], "-power"))
			op = power;
		if (!strcmp(argv[ac], "-seed"))
			op = seed;
		if (!strcmp(argv[ac], "-inm"))
			op = inm;
		if (!strcmp(argv[ac], "-ing"))
			op = ing;
		if (!strcmp(argv[ac], "-s"))
			op = smth;
		if (!strcmp(argv[ac], "-exp"))
			op = exp1;
		if (!strcmp(argv[ac], "-ceil"))
			op = ceil1;
		if (!strcmp(argv[ac], "-round"))
			op = round1;
		if (!strcmp(argv[ac], "-floor"))
			op = floor1;
		if (!strcmp(argv[ac], "-trunc"))
			op = trunc1;
		if (!strcmp(argv[ac], "-log"))
			op = log1;
		if (!strcmp(argv[ac], "-sin"))
			op = sin1;
		if (!strcmp(argv[ac], "-cos"))
			op = cos1;
		if (!strcmp(argv[ac], "-tan"))
			op = tan1;
		if (!strcmp(argv[ac], "-asin"))
			op = asin1;
		if (!strcmp(argv[ac], "-acos"))
			op = acos1;
		if (!strcmp(argv[ac], "-atan"))
			op = atan1;
		if (!strcmp(argv[ac], "-sqr"))
			op = sqr1;
		if (!strcmp(argv[ac], "-sqrt"))
			op = sqrt1;
		if (!strcmp(argv[ac], "-recip"))
			op = recip1;
		if (!strcmp(argv[ac], "-abs"))
			op = abs1;
		if (!strcmp(argv[ac], "-bin"))
			op = bin1;
		if (!strcmp(argv[ac], "-binv"))
			op = binv1;
		if (!strcmp(argv[ac], "-edge"))
			op = edge1;
		if (!strcmp(argv[ac], "-index"))
			op = index1;
		if (!strcmp(argv[ac], "-nan"))
			op = nan1;
		if (!strcmp(argv[ac], "-nanm"))
			op = nanm1;
		if (!strcmp(argv[ac], "-rand"))
			op = rand1;
		if (!strcmp(argv[ac], "-randn"))
			op = randn1;
		if (!strcmp(argv[ac], "-range"))
			op = range1;
		if (!strcmp(argv[ac], "-rank"))
			op = rank1;
		if (!strcmp(argv[ac], "-ranknorm"))
			op = ranknorm1;
		if (!strcmp(argv[ac], "-ztop"))
			op = ztop1;
		if (!strcmp(argv[ac], "-ztopc"))
			op = ztopc1;
		if (!strcmp(argv[ac], "-ptoz"))
			op = ptoz1;
		if (!strcmp(argv[ac], "-ptozc"))
			op = ptozc1;
		if (!strcmp(argv[ac], "-pval"))
			op = pval1;
		if (!strcmp(argv[ac], "-pval0"))
			op = pval01;
		if (!strcmp(argv[ac], "-cpval"))
			op = cpval1;
		// kernel operations
		if (!strcmp(argv[ac], "-dilM"))
			op = dilMk;
		if (!strcmp(argv[ac], "-dilD"))
			op = dilDk;
		if (!strcmp(argv[ac], "-dilF"))
			op = dilFk;
		if (!strcmp(argv[ac], "-dilall"))
			op = dilallk;
		if (!strcmp(argv[ac], "-ero"))
			op = erok;
		if (!strcmp(argv[ac], "-eroF"))
			op = eroFk;
		if (!strcmp(argv[ac], "-fmedian"))
			op = fmediank;
		if (!strcmp(argv[ac], "-fmean"))
			op = fmeank;
		if (!strcmp(argv[ac], "-fmeanu"))
			op = fmeanuk;
		if (!strcmp(argv[ac], "-p")) {
			ac++;
#if defined(_OPENMP)
			int nProcessors = atoi(argv[ac]);
			if (nProcessors < 1) {
				omp_set_num_threads(maxNumThreads);
				printfx("Using %d threads\n", maxNumThreads);
			} else {
				omp_set_num_threads(nProcessors);
				printfx("Using %d threads\n", nProcessors);
			}
#else
			printfx("Warning: not compiled for OpenMP: '-p' ignored\n");
#endif
		} else if ((strlen(argv[ac]) > 4) && (argv[ac][0] == '-') && (isupper(argv[ac][1]))) { // isupper
			// All Dimensionality reduction operations names begin with Capital letter, no other commands do!
			int dim = 0;
			switch (argv[ac][1]) {
			case 'X': //
				dim = 1;
				break;
			case 'Y': // code to be executed if n = 2;
				dim = 2;
				break;
			case 'Z': //
				dim = 3;
				break;
			case 'T': // code to be executed if n = 2;
				dim = 4;
				break;
			}
			if (dim == 0) {
				printfx("Error: unknown dimensionality reduction operation: %s\n", argv[ac]);
				goto fail;
			}
			const char *reduceOp = argv[ac] + 2;
			if (!strcmp(reduceOp, "mean"))
				ok = nifti_dim_reduce(nim, Tmean, dim, 0);
			else if (!strcmp(reduceOp, "std"))
				ok = nifti_dim_reduce(nim, Tstd, dim, 0);
			else if (!strcmp(reduceOp, "sum"))
				ok = nifti_dim_reduce(nim, Tsum, dim, 0);
			else if (!strcmp(reduceOp, "maxn"))
				ok = nifti_dim_reduce(nim, Tmaxn, dim, 0); // test maxn BEFORE max
			else if (!strcmp(reduceOp, "max"))
				ok = nifti_dim_reduce(nim, Tmax, dim, 0);
			else if (!strcmp(reduceOp, "min"))
				ok = nifti_dim_reduce(nim, Tmin, dim, 0);
			else if (!strcmp(reduceOp, "median"))
				ok = nifti_dim_reduce(nim, Tmedian, dim, 0);
			else if (!strcmp(reduceOp, "perc")) {
				ac++;
				int pct = atoi(argv[ac]);
				ok = nifti_dim_reduce(nim, Tperc, dim, pct);
			} else if (!strcmp(reduceOp, "ar1"))
				ok = nifti_dim_reduce(nim, Tar1, dim, 0);
			else {
				printfx("Error unknown dimensionality reduction operation: %s\n", argv[ac]);
				ok = 1;
			}
		} else if (!strcmp(argv[ac], "-roi")) {
			// int , int , int , int , int , int , int , int )
			if ((argc - ac) < 8) {
				printfx("not enough arguments for '-roi'\n"); // start.size for 4 dimensions: user might forget volumes
				goto fail;
			}
			ac++;
			int xmin = atoi(argv[ac]);
			ac++;
			int xsize = atoi(argv[ac]);
			ac++;
			int ymin = atoi(argv[ac]);
			ac++;
			int ysize = atoi(argv[ac]);
			ac++;
			int zmin = atoi(argv[ac]);
			ac++;
			int zsize = atoi(argv[ac]);
			ac++;
			int tmin = atoi(argv[ac]);
			ac++;
			int tsize = atoi(argv[ac]);
			ok = nifti_roi(nim, xmin, xsize, ymin, ysize, zmin, zsize, tmin, tsize);
		} else if (!strcmp(argv[ac], "-bptfm")) {
			NII_NEED_ARGS(2);
			ac++;
			double hp_sigma = strtod(argv[ac], &end);
			ac++;
			double lp_sigma = strtod(argv[ac], &end);
			ok = nifti_bptf(nim, hp_sigma, lp_sigma, 0);
		} else if (!strcmp(argv[ac], "-bptf")) {
			NII_NEED_ARGS(2);
			ac++;
			double hp_sigma = strtod(argv[ac], &end);
			ac++;
			double lp_sigma = strtod(argv[ac], &end);
			// ok = nifti_bptf(nim, hp_sigma, lp_sigma);
			ok = nifti_bptf(nim, hp_sigma, lp_sigma, 1);
#ifdef HAVE_BMP
		} else if (!strcmp(argv[ac], "-bitmap")) {
			ok = nifti_ras(nim);
			if (ok)
				goto fail;
			flt mn, mx;
			ac++;
			nifti_image *nim2 = NULL;
			// If next argument exists and is NOT a flag (doesn't start with '-'),
			// and it's not the last argument (which should be the output bitmap filename),
			// then treat it as an overlay filename.
			int isEdge = 0;
			for (int j = ac; j < argc; ++j) { // skip final filename
					if (argv[j] && !strcmp(argv[j], "-e")) {
							isEdge = 1;
							break;
					}
			}
			if (ac + 1 < argc && argv[ac][0] != '-') {
				if (nii_reject_oversize_aux(argv[ac], "bitmap overlay")) // reject huge overlay before load
					goto fail;
				nim2 = nifti_image_read2(argv[ac], 1);
				if (!nim2) {
					printfx("unable to read %s\n", argv[ac]); // e.g. volume size might differ
					goto fail;
				}
				int overlayNvox3D = 0;
				if (nii_nvox3d_int(nim2, &overlayNvox3D) || nim2->nvox != overlayNvox3D) {
					printfx("bitmap overlay must be an INT_MAX-safe 3D image\n");
					nifti_image_free(nim2);
					goto fail;
				}
				if (nifti_image_change_datatype(nim2, nim->datatype, &ihdr) != 0) {
					printfx("unable to read %s\n", argv[ac]); // e.g. volume size might differ
					nifti_image_free(nim2);
					goto fail;
				}
				ok = nifti_ras(nim2);
				if (ok) {
					nifti_image_free(nim2);
					goto fail;
				}
				if (isEdge) {
					ok = nifti_otsu(nim2, 5, 0);
					if (!ok)
						ok = nifti_dog(nim2, 2.0, 3.2, 0);
				}
				if (ok) {
					nifti_image_free(nim2);
					goto fail;
				}
				if ((nim->nx != nim2->nx) || (nim->ny != nim2->ny) || (nim->nz != nim2->nz)) {
					printfx("overlay dimensions do not match %lld×%lld×%lld != %lld×%lld×%lld \n", (long long)nim->nx, (long long)nim->ny, (long long)nim->nz, (long long)nim2->nx, (long long)nim2->ny, (long long)nim2->nz);
					nifti_image_free(nim2);
					goto fail;
				}
				if (nifti_robust_range(nim2, &mn, &mx, 0)) {
					nifti_image_free(nim2);
					goto fail;
				}
				nim2->cal_min = mn + FLT_EPSILON;
				nim2->cal_max = mx;
				ac++; // consume overlay argument
			} else if (isEdge) {
					//only background image: apply edge to that image
					ok = nifti_otsu(nim, 5, 0);
					if (!ok)
						ok = nifti_dog(nim, 2.0, 3.2, 0);
					if (ok)
						goto fail;
			}
			// Compute robust range for main image
			if (nifti_robust_range(nim, &mn, &mx, 0)) {
				if (nim2) nifti_image_free(nim2);
				goto fail;
			}
			nim->cal_min = mn;
			nim->cal_max = mx;

			int new_argc = argc - ac;
			char **new_argv = argv + ac;
			ok = nim2png(nim, nim2, new_argc, (const char **)new_argv, fout);
			if (nim2) nifti_image_free(nim2);
			nifti_image_free(nim);
			return ok;
#endif
		} else if (!strcmp(argv[ac], "-roc")) {
			//-roc <AROC-thresh> <outfile> [4Dnoiseonly] <truth>
			//-roc <AROC-thresh> <outfile> [4Dnoiseonly] <truth>
			ac++;
			double thresh = strtod(argv[ac], &end);
			ac++;
			int outfile = ac;
			char *fnoise = NULL;
			if (thresh > 0.0) {
				ac++;
				fnoise = argv[ac];
			}
			ac++;
			int truth = ac;
			// ok = nifti_bptf(nim, hp_sigma, lp_sigma);
			ok = nifti_roc(nim, fabs(thresh), argv[outfile], fnoise, argv[truth]);
			if (ac >= argc) {
				printfx("Error: no output filename specified!\n"); // e.g. volume size might differ
				goto fail;
			}
		} else if (!strcmp(argv[ac], "-hollow")) {
			NII_NEED_ARGS(2);
			ac++;
			double thresh = strtod(argv[ac], &end);
			ac++;
			double thick = strtod(argv[ac], &end);
			ok = nifti_hollow(nim, thresh, thick);
		} else if (!strcmp(argv[ac], "-unsharp")) {
			NII_NEED_ARGS(2);
			ac++;
			double sigma = strtod(argv[ac], &end);
			ac++;
			double amount = strtod(argv[ac], &end);
			ok = nifti_unsharp(nim, sigma, sigma, sigma, amount);
		} else if (!strcmp(argv[ac], "-otsu")) {
			ac++;
			int mode = atoi(argv[ac]);
			ok = nifti_otsu(nim, mode, 1);
		} else if (!strcmp(argv[ac], "-dehaze")) {
			ac++;
			int mode = atoi(argv[ac]);
			int zeroFill = 0;
			if (mode < 0)
				zeroFill = -1;
			mode = abs(mode);
			ok = nifti_otsu(nim, mode, zeroFill);
		} else if (!strcmp(argv[ac], "-mesh")) {
			ac++;
			ok = nifti_mesh(nim, ac, argc + 1, argv);
			nifti_image_free(nim);
			return ok;
#ifdef NII2MESH
		} else if (!strcmp(argv[ac], "-bwlabel")) {
			ac++;
#ifdef DT32
			int conn = atoi(argv[ac]);
			size_t dim[3] = {(size_t)nim->nx, (size_t)nim->ny, (size_t)nim->nz};
			flt *img = (flt *)nim->data;
			// int nLabels = bwlabel(img, conn, dim, false, false);
			int nLabels = bwlabel(img, conn, dim, false, true);
			if (nLabels < 1)
				ok = EXIT_FAILURE;
#else
			printfx("'-dt double' does not support bwlabel\n");
			ok = EXIT_FAILURE;
#endif
#endif
		} else if (!strcmp(argv[ac], "-gz")) {
			ac++;
			int mode = atoi(argv[ac]);
			if (mode == 0)
				gzMode = GZ_FALSE;
			else if (mode == 1)
				gzMode = GZ_TRUE;
			else
				gzMode = GZ_ENVIRONMENT;
		} else if (!strcmp(argv[ac], "-h2c"))
			ok = nifti_h2c(nim, false);
		else if (!strcmp(argv[ac], "-c2h"))
			ok = nifti_h2c(nim, true);
		else if (!strcmp(argv[ac], "-sobel_binary"))
			ok = nifti_sobel(nim, 1);
		else if (!strcmp(argv[ac], "-sobel"))
			ok = nifti_sobel(nim, 0);
		else if (!strcmp(argv[ac], "-demean"))
			ok = nifti_demean(nim);
		else if (!strcmp(argv[ac], "-detrend"))
			ok = nifti_detrend_linear(nim);
		else if (!strcmp(argv[ac], "-subsamp2"))
			ok = nifti_subsamp2(nim, 0);
		else if (!strcmp(argv[ac], "-subsamp2offc"))
			ok = nifti_subsamp2(nim, 1);
		else if ((!strcmp(argv[ac], "-robustfov")) || (!strcmp(argv[ac], "-robustv"))) {
			double fovmm = 170.0; // optional millimeter argument; default 170
			if ((ac + 1) < argc) {
				char *e = NULL;
				double v = strtod(argv[ac + 1], &e);
				if ((e != argv[ac + 1]) && (*e == '\0')) { // next token is a pure number
					fovmm = v;
					ac++;
				}
			}
			ok = nifti_robustfov(nim, fovmm);
		}
		else if (!strcmp(argv[ac], "-resize")) {
			NII_NEED_ARGS(4);
			ac++;
			double X = strtod(argv[ac], &end);
			ac++;
			double Y = strtod(argv[ac], &end);
			ac++;
			double Z = strtod(argv[ac], &end);
			ac++;
			int interp_method = atoi(argv[ac]);
			ok = nifti_resize(nim, X, Y, Z, interp_method);
		} else if (!strcmp(argv[ac], "-crop")) {
			NII_NEED_ARGS(2);
			ac++;
			int tmin = atoi(argv[ac]);
			ac++;
			int tsize = atoi(argv[ac]);
			ok = nifti_crop(nim, tmin, tsize);
		} else if (!strcmp(argv[ac], "--compare")) { //--function terminates without saving image
			ac++;
			double thresh = 0.0;
			if (ac < argc) {
				thresh = strtod(argv[ac], &end);
				ac++;
			}
			nifti_compare(nim, argv[ac], thresh);
			// n.b. nifti_compare always terminates
#ifdef NII2MESH
		} else if (!strcmp(argv[ac], "-fdr")) { //--function terminates without saving image
			ac++;
			double qval = strtod(argv[ac], &end);
			nifti_fdr(nim, qval); // always terminates
#endif
#ifdef HAVE_CONFORM
		} else if (!strcmp(argv[ac], "-ras")) {
			ok = nifti_ras(nim);
		} else if ((!strcmp(argv[ac], "-reslice_nn")) || (!strcmp(argv[ac], "--reslice_nn"))) {
			ac++;
			ok = nifti_reslice(nim, argv[ac], 0);
		} else if ((!strcmp(argv[ac], "-reslice")) || (!strcmp(argv[ac], "--reslice"))) {
			ac++;
			ok = nifti_reslice(nim, argv[ac], 1);
		} else if ((!strcmp(argv[ac], "-reslice_mask")) || (!strcmp(argv[ac], "--reslice_mask"))) {
			ac++;
			ok = nifti_reslice_mask(nim, argv[ac]);
		} else if ((!strcmp(argv[ac], "-conform")) || (!strcmp(argv[ac], "--conform"))) {
			ok = nifti_conform(nim);
		} else if ((!strcmp(argv[ac], "-comply")) || (!strcmp(argv[ac], "--comply"))) {
			ac++;
			int nx = atoi(argv[ac]);
			ac++;
			int ny = atoi(argv[ac]);
			ac++;
			int nz = atoi(argv[ac]);
			ac++;
			double dx = strtod(argv[ac], &end);
			ac++;
			double dy = strtod(argv[ac], &end);
			ac++;
			double dz = strtod(argv[ac], &end);
			ac++;
			double f_high = strtod(argv[ac], &end);
			ac++;
			const int isLinear = atoi(argv[ac]);
			int outDims[3] = {nx, ny, nz};
			const float outPixDims[3] = {dx, dy, dz};
			printfx("Comply dim %d*%d*%d, pixdim %g*%g*%g, f_high %g linear %d\n", nx, ny, nz, dx, dy, dz, f_high, isLinear);
			ok = nifti_comply(nim, outDims, outPixDims, f_high, isLinear);
#endif
		} else if (!strcmp(argv[ac], "-close")) {
			NII_NEED_ARGS(3);
			// "-close 1 2 3" with arguments iso, dx1, dx2 is an alias for
			// niimath scalar -thr $iso -binv -edt -thr $dx1 -binv -edt -thr $dx2 -bin -mul $iso -mas scalar imgout
			ac++;
			double iso = strtod(argv[ac], &end);
			ac++;
			double dx1 = strtod(argv[ac], &end);
			ac++;
			double dx2 = strtod(argv[ac], &end);
			ok = nifti_close(nim, iso, dx1, dx2);
		} else if (!strcmp(argv[ac], "-dilate")) {
			NII_NEED_ARGS(2);
			ac++;
			double iso = strtod(argv[ac], &end);
			ac++;
			double dx = strtod(argv[ac], &end);
			ok = nifti_dilate(nim, iso, dx);
		} else if (!strcmp(argv[ac], "-erode")) {
			NII_NEED_ARGS(2);
			ac++;
			double iso = strtod(argv[ac], &end);
			ac++;
			double dx = strtod(argv[ac], &end);
			ok = nifti_erode(nim, iso, dx);
		} else if (!strcmp(argv[ac], "-unifize")) {
			int do_gm = 0;   /* optional trailing '-GM' (AFNI 3dUnifize): gray-matter global scaling */
			if ((ac + 1) < argc && !strcmp(argv[ac + 1], "-GM")) { do_gm = 1; ac++; }
			ok = nifti_unifize(nim, do_gm);
		} else if (!strcmp(argv[ac], "-n4")) {
#ifdef HAVE_N4
			ac++;
			ok = nifti_n4_wrap(nim, &ac, argc, argv, fout, gzMode);
#else
			printfx("-n4 requires a build with N4 bias-field correction (rebuild with N4=1 or -DENABLE_N4=ON)\n");
			goto fail;
#endif
		}
#ifdef HAVE_ALLINEATE
		else if (!strcmp(argv[ac], "-allineate")) {
			ac++;
			if (ac >= argc) {
				printfx("-allineate requires a base image argument\n");
				goto fail;
			}
			char *al_basefile = argv[ac];
			al_opts al_options = al_opts_default();
			/* All sub-options (incl. -weight, gated by AL_CAP_WEIGHT) go through the single shared
			   parser choke-point, which stops (backing up) at the first token it does not recognize. */
			if (al_parse_subopts(&ac, argc, argv, &al_options, "-allineate", AL_CAP_ALL))
				goto fail;
			ok = nifti_allineate_wrap(nim, al_basefile, fin, al_options);
		}
		else if (!strcmp(argv[ac], "-deface")) {
			const char *cmd = argv[ac];
			al_opts df_opts = al_opts_default();
			ac++;
			if (ac + 1 >= argc) {
				printfx("%s requires template and mask arguments\n", cmd);
				goto fail;
			}
			char *tmpl_file = argv[ac]; ac++;
			char *mask_file = argv[ac];
			/* -deface implements cost tuning + final interp AND the fast engine; the
			   seed/matrix/master workflow options are rejected at parse time. Fast is the
			   DEFAULT cost (as for -allineate): a bare -deface runs the fast engine; -cost
			   hel/lpc/lpa/ls selects the ordinary AFNI-style engine. */
			if (al_parse_subopts(&ac, argc, argv, &df_opts, cmd, AL_CAP_TUNING | AL_CAP_FINAL | AL_CAP_FAST))
				goto fail;
			/* Fast cannot honor -warp/-interp/-source_automask/-dark_automask. If any is
			   present WITHOUT an explicit -cost fast, stay on the ordinary engine; if -cost
			   fast was explicit, reject (a privacy command must not silently drop tuning). */
			int df_fast_incompat = df_opts.source_automask || df_opts.dark_automask ||
			                       (df_opts.cli_set & (AL_CLI_WARP | AL_CLI_INTERP));
			if (!df_opts.fast && !(df_opts.cli_set & AL_CLI_COST) && !df_fast_incompat)
				df_opts.fast = AL_ENGINE_FAST_X;
			if (df_opts.fast && df_fast_incompat) {
				printfx("** -deface fast/fastx/fasthel/fastcr does not support -warp/-interp/-source_automask/-dark_automask; use -cost hel\n");
				goto fail;
			}
			ok = nifti_deface_wrap(nim, tmpl_file, mask_file, df_opts);
		}
		else if (!strcmp(argv[ac], "-reface")) {
			/* -reface <tmpl> <shell> <weight>: anonymize the loaded subject. Three REQUIRED
			   positional files (weight is mandatory, as in AFNI). fast is DEFAULT; an explicit
			   -cost hel/lpc/lpa/ls selects the ordinary engine. */
			const char *cmd = argv[ac];
			al_opts rf_opts = al_opts_default();
			ac++;
			if (ac + 2 >= argc) {
				printfx("%s requires template, shell, and weight arguments (%s <tmpl> <shell> <weight>)\n", cmd, cmd);
				goto fail;
			}
			char *rf_tmpl = argv[ac]; ac++;
			char *rf_shell = argv[ac]; ac++;
			rf_opts.weight = argv[ac];   /* weight is positional + REQUIRED (drives the fit) */
			/* No AL_CAP_FINAL: the shell is always back-projected nearest-neighbour (to preserve its
			   -/0/+ labels), so -final would be silently ignored — reject it at parse time instead. */
			if (al_parse_subopts(&ac, argc, argv, &rf_opts, cmd, AL_CAP_TUNING | AL_CAP_FAST))
				goto fail;
			int rf_fast_incompat = rf_opts.source_automask || rf_opts.dark_automask ||
			                       (rf_opts.cli_set & (AL_CLI_WARP | AL_CLI_INTERP));
			if (!rf_opts.fast && !(rf_opts.cli_set & AL_CLI_COST) && !rf_fast_incompat)
				rf_opts.fast = AL_ENGINE_FAST_X;
			if (rf_opts.fast && rf_fast_incompat) {
				printfx("** -reface fast/fastx/fasthel/fastcr does not support -warp/-interp/-source_automask/-dark_automask; use -cost hel\n");
				goto fail;
			}
			ok = nifti_reface_wrap(nim, rf_tmpl, rf_shell, rf_opts);
		}
#ifdef HAVE_QWARP
		else if (!strcmp(argv[ac], "-qwarp")) {
			/* -qwarp <base>: nonlinear registration to <base>. nim must already be
			   unifized + skull-stripped + affine-aligned + share the base grid. */
			ac++;
			if (ac >= argc) { printfx("-qwarp requires a base image argument (-qwarp <base>)\n"); goto fail; }
			ok = nifti_qwarp_wrap(nim, argv[ac]);
		}
#endif
#endif
#ifdef HAVE_MEDIC
		else if (!strcmp(argv[ac], "-unwarp")) {
			ac++;
			ok = nifti_unwarp_wrap(nim, &ac, argc, argv);
			if (ok)
				goto fail;
			continue; // ac already advanced past the map and axis
		}
#endif
#if defined(HAVE_FMAP) && defined(HAVE_ROMEO)
		else if (!strcmp(argv[ac], "-fmapprep")) {
			ac++;
			ok = nifti_fmapprep_wrap(nim, &ac, argc, argv);
			if (ok)
				goto fail;
			continue; // ac already advanced past the magnitude and deltaTE
		}
#endif
#ifdef HAVE_FMAP
		else if (!strcmp(argv[ac], "-fugue")) {
			ac++;
			ok = nifti_fugue_wrap(nim, &ac, argc, argv);
			if (ok)
				goto fail;
			continue; // ac already advanced past the fieldmap, dwell and direction
		}
#endif
		else if (!strcmp(argv[ac], "-refill-gefm") || !strcmp(argv[ac], "-refill-epifm") ||
			!strcmp(argv[ac], "-refill-centre") || !strcmp(argv[ac], "-refill-unwarp")) {
#ifdef HAVE_REFILL
			const char *cmd = argv[ac];
			ac++;
			ok = nifti_refill_wrap(nim, cmd, &ac, argc, argv, gzMode);
			if (ok)
				goto fail;
			continue; // ac already advanced past the positionals and sub-options
#else
			printfx("'%s' requires a build with REFILL=1 (or -DENABLE_REFILL=ON; needs ROMEO)\n", argv[ac]);
			goto fail;
#endif
		}
#ifdef HAVE_MOCO
		else if (!strcmp(argv[ac], "-moco")) {
			ac++;
			ok = nifti_moco_wrap(nim, &ac, argc, argv, fout, &no_image_out);
			if (ok)
				goto fail;
			continue; // ac already advanced past any -1Dfile pair
		}
		else if (!strcmp(argv[ac], "-confounds")) {
			ac++;
			if (nifti_confounds_wrap(nim, &ac, argc, argv))
				goto fail;
			continue;
		}
		else if (!strcmp(argv[ac], "-resample")) {
			ac++;
			if (nifti_resample_wrap(nim, &ac, argc, argv, &no_image_out, gzMode))
				goto fail;
			continue;
		}
#ifndef DT32
		else if (!strcmp(argv[ac], "-frisgo") || !strcmp(argv[ac], "-mp2rage") || !strcmp(argv[ac], "-optcom") ||
		         !strcmp(argv[ac], "-boldref")) {
			printfx("'-dt double' does not support %s (float32 only)\n", argv[ac]);
			goto fail;
		}
#else
		else if (!strcmp(argv[ac], "-frisgo")) {
			ac++;
			if (nifti_frisgo(nim, &ac, argc, argv))
				goto fail;
			continue;
		}
		else if (!strcmp(argv[ac], "-mp2rage")) {
			ac++;
			if (nifti_mp2rage(nim, &ac, argc, argv))
				goto fail;
			continue;
		}
		else if (!strcmp(argv[ac], "-optcom")) {
			ac++;
			if (nifti_optcom(nim, &ac, argc, argv))
				goto fail;
			continue;
		}
		else if (!strcmp(argv[ac], "-boldref")) {
			if (ac + 2 >= argc) {   /* both names must precede the output name (op-loop gotcha) */
				printfx("-boldref requires <reference> <json> followed by further operations\n");
				goto fail;
			}
			if (nii_boldref(nim, argv[ac + 1], argv[ac + 2], gzMode))
				goto fail;
			ac += 3;
			continue;
		}
#endif
#endif
#ifdef HAVE_STC
		else if (!strcmp(argv[ac], "-stc")) {
			ac++;
			ok = nifti_stc_wrap(nim, &ac, argc, argv);
			if (ok)
				goto fail;
			continue; // ac already advanced past --slicetiming and any -tzero pair
		}
#endif
		else if (!strcmp(argv[ac], "-calc")) {
#ifdef HAVE_CALC
			NII_NEED_ARGS(1);
			ac++;
			ok = nifti_calc_wrap(nim, &ac, argc, argv, calc_rand_seed);
			if (ok)
				goto fail;
			continue; // ac already advanced past expression and any sub-options
#else
			printfx("-calc requires a build with HAVE_CALC enabled (rebuild without CALC=0 / with -DENABLE_CALC=ON)\n");
			goto fail;
#endif
		}
#ifdef HAVE_ROMEO
		else if (!strcmp(argv[ac], "-romeo")) {
			/* -romeo <mag|none> [options]: ROMEO phase unwrapping. Phase rescaling inspects the
			   unscaled stored values, so it is only well defined when -romeo is the first
			   computational operation (romeo_run enforces that, unless -no-phase-rescale). */
			ac++;
			ok = nifti_romeo_wrap(nim, fin, &ac, argc, argv, op_is_first, &ihdr, gzMode);
			if (ok)
				goto fail;
			continue; // ac already advanced past every consumed sub-option
		}
#else
		else if (!strcmp(argv[ac], "-romeo")) {
			printfx("-romeo requires a build with ROMEO phase unwrapping enabled (rebuild without ROMEO=0 / with -DENABLE_ROMEO=ON)\n");
			goto fail;
		}
#endif
#ifdef HAVE_GPL
		/* "-spmcoreg" kept as a silent backward-compat alias for "-spm_coreg" */
		else if (!strcmp(argv[ac], "-spm_coreg") || !strcmp(argv[ac], "-spmcoreg")) {
			ok = nii_spmcoreg(nim, fin, &ac, argc, argv, DT_CALC == DT_FLOAT64);
			if (ok)
				goto fail;
		}
		else if (!strcmp(argv[ac], "-spm_deface")) {
			ok = nii_spm_deface(nim, &ac, argc, argv, DT_CALC == DT_FLOAT64);
			if (ok)
				goto fail;
		}
#else
		else if (!strcmp(argv[ac], "-spm_coreg") || !strcmp(argv[ac], "-spmcoreg") || !strcmp(argv[ac], "-spm_deface")) {
			printfx("%s requires a build with the optional GPL module (see https://github.com/rordenlab/niimath_gpl)\n", argv[ac]);
			goto fail;
		}
#endif
		/* -skullstrip: AFNI-style surface skull stripping (skullstrip.c).
		 * NOTE THE SEMANTIC REUSE: this name previously aliased the template+mask
		 * removal now spelled -deface, and errored with a migration hint. It now
		 * names a different operation that takes NO template and NO mask. Scripts
		 * written against the old error get working-but-different behaviour; the
		 * -deface path is untouched. See README. */
		else if (!strcmp(argv[ac], "-skullstrip")) {
#ifdef HAVE_SKULLSTRIP
			// `-faithful` selects the pre-optimisation deformation kernel: same algorithm,
			// but bit-identical to the release the parity numbers were measured against, so a
			// regression diff has something exact to compare with. THE PEEK RULE, which applies
			// to every sub-option in this loop: `argc` was decremented above so argv[argc] is
			// the OUTPUT filename and is still a valid pointer, so peek one PAST it
			// (ac + 1 <= argc, NOT < argc). Otherwise a trailing `-skullstrip -faithful` makes
			// "-faithful" the output name and silently writes a file called that after a full
			// strip. A retired op learned this the expensive way; do not weaken it to < argc.
			int ssFast = 1;
			if ((ac + 1 <= argc) && (!strcmp(argv[ac + 1], "-faithful"))) {
				if (ac + 1 >= argc) { // it is sitting where the output name has to be
					printfx("skullstrip: -faithful must come before the output name\n");
					goto fail;
				}
				ssFast = 0;
				ac += 1;
			}
			// Catch the LEGACY two-operand form before doing 5-100 seconds of work.
			// `-skullstrip` used to mean `-skullstrip <tmpl> <mask>` (now `-deface`), and the
			// new op takes no arguments -- so an old command line would run the whole strip
			// and only then fail on a leftover positional token, with a generic message.
			// argc was decremented before this loop so argv[argc] is the output name; a
			// non-option token strictly before it can only be a stale operand.
			if (ac + 1 < argc && argv[ac + 1][0] != '-') {
				printfx("'-skullstrip' takes no arguments: it needs no template and no mask.\n");
				printfx("This name previously aliased the template+mask operation, which is now "
						"'-deface <tmpl> <mask>' and is unchanged. Use that instead.\n");
				ok = 1;
			} else
				ok = nifti_skullstrip(nim, current_in_datatype, ssFast);
#else
			printfx("'-skullstrip' requires a build with SKULLSTRIP=1 (or -DENABLE_SKULLSTRIP=ON)\n");
			printfx("(this name previously aliased -deface; that operation is still available as -deface)\n");
			ok = 1;
#endif
		}
		else if (!strcmp(argv[ac], "-edt"))
			ok = nifti_edt(nim);
		else if (!strcmp(argv[ac], "-scale01"))
			ok = nifti_scale01(nim);
		else if (!strcmp(argv[ac], "-sedt"))
			ok = nifti_sedt(nim);
		else if (!strcmp(argv[ac], "-edginess"))
			ok = nifti_edginess(nim);
		else if (!strcmp(argv[ac], "-fillh"))
			ok = nifti_fillh(nim, 0);
		else if (!strcmp(argv[ac], "-fillh26"))
			ok = nifti_fillh(nim, 1);
		else if (!strcmp(argv[ac], "-kernel")) {
			ac++;
			if (kernel != NULL)
				free(kernel);
			kernel = NULL;
			if (!strcmp(argv[ac], "3D"))
				kernel = make_kernel(nim, &nkernel, 3, 3, 3);
			if (!strcmp(argv[ac], "2D"))
				kernel = make_kernel(nim, &nkernel, 3, 3, 1);
			if (!strcmp(argv[ac], "boxv")) {
				ac++;
				int vx = atoi(argv[ac]);
				kernel = make_kernel(nim, &nkernel, vx, vx, vx);
			}
			if (!strcmp(argv[ac], "sphere")) {
				ac++;
				double mm = strtod(argv[ac], &end);
				kernel = make_kernel_sphere(nim, &nkernel, mm);
			}
			if (!strcmp(argv[ac], "file")) {
				ac++;
				kernel = make_kernel_file(nim, &nkernel, argv[ac]);
			}
			if (!strcmp(argv[ac], "gauss")) {
				ac++;
				double mm = strtod(argv[ac], &end);
				kernel = make_kernel_gauss(nim, &nkernel, mm);
			}
			if (!strcmp(argv[ac], "box")) { // all voxels in a cube of width <size> mm centered on target voxel");
				ac++;
				double mm = strtod(argv[ac], &end);
				int vx = (2 * floor(mm / nim->dx)) + 1;
				int vy = (2 * floor(mm / nim->dy)) + 1;
				int vz = (2 * floor(mm / nim->dz)) + 1;
				kernel = make_kernel(nim, &nkernel, vx, vy, vz);
			}
			if (!strcmp(argv[ac], "boxv3")) {
				ac++;
				int vx = atoi(argv[ac]);
				ac++;
				int vy = atoi(argv[ac]);
				ac++;
				int vz = atoi(argv[ac]);
				kernel = make_kernel(nim, &nkernel, vx, vy, vz);
			}
			if (kernel == NULL) {
				printfx("Error: '-kernel' option failed.\n"); // e.g. volume size might differ
				ok = 1;
			}
		} else if (!strcmp(argv[ac], "-tensor_2lower")) {
			ok = nifti_tensor_2(nim, 0);
		} else if (!strcmp(argv[ac], "-tensor_2upper")) {
			ok = nifti_tensor_2(nim, 1);
		} else if (!strcmp(argv[ac], "-tensor_decomp")) {
			ok = nifti_tensor_decomp(nim, 1, gzMode);
		} else if (!strcmp(argv[ac], "-tensor_decomp_lower")) {
			ok = nifti_tensor_decomp(nim, 0, gzMode);
		} else if (!strcmp(argv[ac], "-save")) {
			ac++;
			char *fout2 = argv[ac];
			if (nifti_set_filenames(nim, fout2, 1, 1))
				ok = 1;
			else {
				ok = nifti_save(nim, "", gzMode); // propagate a failed intermediate -save
				nifti_set_filenames(nim, fout, 0, 1); // check=0: fout was validated at startup; a failed restore leaves fname NULL
			}
		} else if (!strcmp(argv[ac], "-restart")) {
			ac++;
			const char *restart_file = argv[ac];
			// within the op loop argc already excludes the output + trailing -odt, so argv[ac+1]
			// (if present) is the next executable op; NULL = save-only, wide-safe. The replacement
			// image is datatype-converted below, so RGB expansion is accounted for.
			const char *next_op = ((ac + 1) < argc) ? argv[ac + 1] : NULL;
			if (nii_admit_file_before_load(restart_file, next_op, 1)) {
				nifti_image_free(nim);
				if (kernel != NULL)
					free(kernel);
				return 2;
			}
			if (kernel != NULL)
				printfx("Warning: 'restart' resets the kernel\n"); // e.g. volume size might differ
			nifti_image_free(nim);
			if (kernel != NULL)
				free(kernel);
			kernel = NULL;
			nim = nifti_image_read(restart_file, 1);
			if (!nim)
				ok = 1; // error
			else {
				// match the initial-load handling: convert the replacement image to the
				// calculation datatype (else later ops read raw ints as floats), and
				// restore the output name so we save to fout (not overwrite the restart input)
				in_hdr rhdr = set_input_hdr(nim);
				if (nii_admit_image_for_op(nim, next_op, 1, restart_file)) {
					nifti_image_free(nim);
					return 2;
				} else if (nifti_image_change_datatype(nim, dtCalc, &rhdr) != 0) {
					nifti_image_free(nim); nim = NULL; ok = 1;
				} else if (nii_admit_image_for_op(nim, next_op, 0, restart_file)) {
					nifti_image_free(nim);
					return 2;
				} else if (nifti_set_filenames(nim, fout, 0, 1)) {
					nifti_image_free(nim); nim = NULL; ok = 1;
				} else
					current_in_datatype = rhdr.datatype;
			}
		} else if (!strcmp(argv[ac], "-grid")) {
			NII_NEED_ARGS(2);
			ac++;
			double v = strtod(argv[ac], &end);
			ac++;
			int s = atoi(argv[ac]);
			ok = nifti_grid(nim, v, s);
		} else if (!strcmp(argv[ac], "-dog") || !strcmp(argv[ac], "-dogx") ||
		           !strcmp(argv[ac], "-dogy") || !strcmp(argv[ac], "-dogz") ||
		           !strcmp(argv[ac], "-dogr")) {
			int orient = 0;
			if (!strcmp(argv[ac], "-dogx"))
				orient = 1;
			if (!strcmp(argv[ac], "-dogy"))
				orient = 2;
			if (!strcmp(argv[ac], "-dogz"))
				orient = 3;
			if (!strcmp(argv[ac], "-dogr"))
				orient = -1;
			ac++;
			double pos = strtod(argv[ac], &end);
			ac++;
			double neg = strtod(argv[ac], &end);
			ok = nifti_dog(nim, pos, neg, orient);
		} else if (!strcmp(argv[ac], "-qform")) {
			ac++;
			int c = atoi(argv[ac]);
			printfx("qform_code: %d -> %d\n", nim->qform_code, c);
			nim->qform_code = c;
		} else if (!strcmp(argv[ac], "-sform")) {
			ac++;
			int c = atoi(argv[ac]);
			printfx("sform_code: %d -> %d\n", nim->sform_code, c);
			nim->sform_code = c;
		} else if (!strcmp(argv[ac], "-tfce")) {
			NII_NEED_ARGS(3);
			ac++;
			double H = strtod(argv[ac], &end);
			ac++;
			double E = strtod(argv[ac], &end);
			ac++;
			int c = atoi(argv[ac]);
			ok = nifti_tfce(nim, H, E, c);
		} else if (!strcmp(argv[ac], "-tfceS")) {
			NII_NEED_ARGS(7);
			ac++;
			double H = strtod(argv[ac], &end);
			ac++;
			double E = strtod(argv[ac], &end);
			ac++;
			int c = atoi(argv[ac]);
			ac++;
			int x = atoi(argv[ac]);
			ac++;
			int y = atoi(argv[ac]);
			ac++;
			int z = atoi(argv[ac]);
			ac++;
			double tfce_thresh = strtod(argv[ac], &end);
			ok = nifti_tfceS(nim, H, E, c, x, y, z, tfce_thresh);
		} else if (op == unknown) {
			printfx("!!Error: unsupported operation '%s'\n", argv[ac]);
			goto fail;
		}
		if ((op >= dilMk) && (op <= fmeanuk)) {
			if (kernel == NULL)
				kernel = make_kernel(nim, &nkernel, 3, 3, 3);
			if (kernel == NULL)
				ok = 1;
			else
				ok = nifti_kernel(nim, op, kernel, nkernel);
		}
		if ((op >= exp1) && (op <= ptoz1))
			ok = nifti_unary(nim, op);
		if ((op >= add) && (op < exp1)) { // binary operations
			ac++;
			double v = strtod(argv[ac], &end);
			// if (end == argv[ac]) {
			if (strlen(argv[ac]) != (end - argv[ac])) { // "4d" will return numeric "4"
				if ((op == thr) || (op == uthr) || (op == power) || (op == clamp) || (op == uclamp) || (op == thrp) || (op == thrP) || (op == uthrp) || (op == uthrP) || (op == seed)) {
					printfx("Error: '%s' expects numeric value\n", argv[ac - 1]);
					goto fail;
				} else
					ok = nifti_binary(nim, argv[ac], op);
			} else {
				if (op == add)
					ok = nifti_rescale(nim, 1.0, v);
				if (op == sub)
					ok = nifti_rescale(nim, 1.0, -v);
				if (op == mul)
					ok = nifti_rescale(nim, v, 0.0);
				if (op == divX)
					ok = nifti_rescale(nim, 1.0 / v, 0.0);
				if (op == mod)
					ok = nifti_rem(nim, v, 1);
				if (op == rem)
					ok = nifti_rem(nim, v, 0);
				if (op == mas) {
					printfx("Error: -mas expects image not number\n");
					goto fail;
				}
				if (op == power)
					ok = nifti_binary_power(nim, v);
				if (op == thr)
					ok = nifti_thr(nim, v, 0, 0.0);
				if ((op == clamp) || (op == uclamp) || (op == thrp) || (op == thrP) || (op == uthrp) || (op == uthrP))
					ok = nifti_thrp(nim, v, op);
				if (op == uthr)
					ok = nifti_thr(nim, v, 1, 0.0);
				if (op == max)
					ok = nifti_max(nim, v, 0);
				if (op == min)
					ok = nifti_max(nim, v, 1);
				if (op == inm)
					ok = nifti_inm(nim, v);
				if (op == ing)
					ok = nifti_ing(nim, v);
				if (op == smth)
					ok = nifti_smooth_gauss(nim, v, v, v, -6.0);
				if (op == seed) {
					const char *ss = argv[ac];
					while (isspace((unsigned char)*ss))
						ss++;
					char *uend = NULL;
					errno = 0;
					unsigned long long uv = (*ss != '\0' && *ss != '-') ? strtoull(ss, &uend, 10) : 0ULL;
					int exact_u64 = (uend != NULL && uend != ss && *uend == '\0' && errno != ERANGE);
#if ULLONG_MAX > UINT64_MAX
					if (exact_u64 && uv > (unsigned long long)UINT64_MAX)
						exact_u64 = 0;
#endif
					if (exact_u64) {
						srand((unsigned)uv);
#ifdef HAVE_CALC
						calc_rand_seed = (uint64_t)uv;
#endif
					} else {
						double sv = v;
						if ((sv > 0) && (sv < 1))
							sv *= RAND_MAX;
						double asv = fabs(sv);
						if (asv >= 0.0 && asv < ((double)UINT_MAX + 1.0))
							srand((unsigned)asv);
						else if (asv >= ((double)UINT_MAX + 1.0) && asv < ((double)(1ULL << 63) * 2.0))
							srand((unsigned)(uint64_t)asv);
#ifdef HAVE_CALC
						double av = fabs(v);
						if (av > 0.0 && av < 1.0)
							av *= 2147483647.0;
						if (calc_expr_isfinite(av) && av >= 0.0 && av < ((double)(1ULL << 63) * 2.0))
							calc_rand_seed = (uint64_t)av;
#endif
					}
				}
			}
		} // binary operations
		if (ok != 0)
			goto fail;  /* fail: frees nim + kernel; every error site sets ok=1 */
		ac++;
	}
	int save_rc = 0;
	if (!no_image_out) {   /* -moco -relative published its sidecar; converting and saving the untouched 4D input would be waste */
		float odtSlope = 1.0f, odtInter = 0.0f;
		if (odtScaled)
			nifti_odt_scale(nim, dtOut, &odtSlope, &odtInter);
		// convert data to output type (-odt)
		if (nifti_image_change_datatype(nim, dtOut, &ihdr) != 0)
			goto fail;  /* free nim + kernel before bailing (long-lived WASM worker) */
		nim->scl_slope = odtSlope;   // the conversion resets these; stamp the range-preserving scaling
		nim->scl_inter = odtInter;
		// if we get here, write the output dataset
		save_rc = nifti_save(nim, "", gzMode); // propagate a failed write (bad dir/disk full)
	}
	// and clean up memory
	nifti_image_free(nim);
	if (kernel != NULL)
		free(kernel);
	return save_rc;

fail:
	nifti_image_free(nim);
	if (kernel != NULL)
		free(kernel);
	return 1;
}
