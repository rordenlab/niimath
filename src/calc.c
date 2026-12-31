/*
 * BSD 2-Clause License
 *
 * Copyright (c) 2026, Chris Rorden's Lab / niimath contributors
 * All rights reserved.
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions are met:
 *
 * 1. Redistributions of source code must retain the above copyright notice, this
 *    list of conditions and the following disclaimer.
 *
 * 2. Redistributions in binary form must reproduce the above copyright notice,
 *    this list of conditions and the following disclaimer in the documentation
 *    and/or other materials provided with the distribution.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
 * AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
 * IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
 * DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
 * FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
 * DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
 * SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
 * CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
 * OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
 * OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
 */

/* calc.c - minccalc-style expression math CLI (--calc) and pipeline (-calc) NIfTI driver.
 *
 * The expression compiler and strict-FP evaluator live in calc_expr.c (compiled separately
 * with -fno-fast-math -ffp-contract=off). This file handles NIfTI I/O, geometry validation,
 * native scalar datatype chunk reading, OpenMP chunk dispatch, datatype/scaling conversion,
 * and CLI parsing. All diagnostics go through printfx() (never stdout) so piping '-' works.
 */

#ifdef HAVE_CALC

#include <ctype.h>
#include <errno.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "calc.h"
#include "print.h"
#ifdef _OPENMP
#include <omp.h>
#endif

#define CALC_MAX_TEXT_BYTES ((size_t)(16u * 1024u * 1024u))

typedef struct {
	const void *data;
	int datatype;
	double slope;
	double inter;
	int scaled;
	nvox_t nvox3d;
	nvox_t nt;
} calc_input_view_t;

typedef struct {
	char **items;
	size_t count;
	size_t cap;
} calc_strvec_t;

static void calc_strvec_free(calc_strvec_t *v, int free_elems) {
	if (!v) return;
	if (free_elems && v->items) {
		for (size_t i = 0; i < v->count; i++)
			free(v->items[i]);
	}
	free(v->items);
	v->items = NULL;
	v->count = 0;
	v->cap = 0;
}

static int calc_strvec_push(calc_strvec_t *v, char *s) {
	if (v->count >= v->cap) {
		size_t new_cap = (v->cap == 0) ? 16 : v->cap * 2;
		size_t bytes = 0;
		if (new_cap < v->cap || nii_mul_size(new_cap, sizeof(char *), &bytes))
			return 1;
		char **p = (char **)realloc(v->items, bytes);
		if (!p) return 1;
		v->items = p;
		v->cap = new_cap;
	}
	v->items[v->count++] = s;
	return 0;
}

static int calc_is_zst_name(const char *fn) {
	if (!fn) return 0;
	size_t n = strlen(fn);
	return (n >= 4) && (!strcmp(fn + n - 4, ".zst") || !strcmp(fn + n - 4, ".ZST"));
}

static int calc_is_supported_scalar_dt(int dt) {
	switch (dt) {
		case DT_UINT8:
		case DT_INT8:
		case DT_INT16:
		case DT_UINT16:
		case DT_INT32:
		case DT_UINT32:
		case DT_INT64:
		case DT_UINT64:
		case DT_FLOAT32:
		case DT_FLOAT64:
			return 1;
		default:
			return 0;
	}
}

static int calc_is_supported_out_dt(int dt) {
	switch (dt) {
		case DT_UINT8:
		case DT_INT16:
		case DT_UINT16:
		case DT_INT32:
		case DT_FLOAT32:
		case DT_FLOAT64:
			return 1;
		default:
			return 0;
	}
}

static int calc_parse_long(const char *s, long *out) {
	if (!s || !*s || isspace((unsigned char)s[0]))
		return 1;
	errno = 0;
	char *end = NULL;
	long v = strtol(s, &end, 10);
	if (end == s || *end != '\0' || errno == ERANGE)
		return 1;
	*out = v;
	return 0;
}

static int calc_parse_illegal_value(const char *s, double *out) {
	if (!s || !*s || isspace((unsigned char)s[0]))
		return 1;
	if ((s[0] == 'n' || s[0] == 'N') &&
	    (s[1] == 'a' || s[1] == 'A') &&
	    (s[2] == 'n' || s[2] == 'N') &&
	    s[3] == '\0') {
		*out = calc_expr_nan();
		return 0;
	}
	char *end = NULL;
	double v = strtod(s, &end);
	if (end == s || *end != '\0' || !calc_expr_isfinite(v))
		return 1;
	*out = v;
	return 0;
}

static int calc_parse_seed(const char *s, uint64_t *out) {
	if (!s || !*s || isspace((unsigned char)s[0]) || s[0] == '-')
		return 1;
	errno = 0;
	char *end = NULL;
	unsigned long long uv = strtoull(s, &end, 10);
	if (end != s && *end == '\0') {
		if (errno == ERANGE)
			return 1;
#if ULLONG_MAX > UINT64_MAX
		if (uv > (unsigned long long)UINT64_MAX)
			return 1;
#endif
		*out = (uint64_t)uv;
		return 0;
	}
	/* Reject hex notation so numeric seeds stay strictly decimal. */
	if ((s[0] == '0' && (s[1] == 'x' || s[1] == 'X')) ||
	    (s[0] == '+' && s[1] == '0' && (s[2] == 'x' || s[2] == 'X')))
		return 1;
	errno = 0;
	end = NULL;
	double v = strtod(s, &end);
	if (end == s || *end != '\0' || !calc_expr_isfinite(v) || v < 0.0)
		return 1;
	if (v > 0.0 && v < 1.0)
		v *= 2147483647.0;
	if (!(v >= 0.0 && v < ((double)(1ULL << 63) * 2.0)))
		return 1;
	*out = (uint64_t)v;
	return 0;
}

static void calc_init_input_view(calc_input_view_t *iv, const nifti_image *nim,
                                 nvox_t nvox3d, nvox_t nt) {
	iv->data = nim->data;
	iv->datatype = nim->datatype;
	iv->nvox3d = nvox3d;
	iv->nt = nt;
	if (nim->scl_slope == 0.0) {
		/* NIfTI specification: scl_slope == 0 means unscaled (ignore scl_inter). */
		iv->slope = 1.0;
		iv->inter = 0.0;
		iv->scaled = 0;
	} else {
		iv->slope = nim->scl_slope;
		iv->inter = nim->scl_inter;
		iv->scaled = (iv->slope != 1.0 || iv->inter != 0.0);
	}
}

/* Read `w` contiguous voxels within volume `t` starting at 3D index `v`. */
static void calc_read_chunk(const calc_input_view_t *iv, nvox_t t, nvox_t v,
                            size_t w, double *dst) {
	size_t off = (size_t)((iv->nt == 1 ? 0 : t * iv->nvox3d) + v);
	switch (iv->datatype) {
		case DT_FLOAT64: {
			const double *p = (const double *)iv->data + off;
			if (!iv->scaled) {
				memcpy(dst, p, w * sizeof(double));
				return;
			}
			for (size_t i = 0; i < w; i++)
				dst[i] = p[i] * iv->slope + iv->inter;
			return;
		}
		case DT_FLOAT32: {
			const float *p = (const float *)iv->data + off;
			if (!iv->scaled) {
				for (size_t i = 0; i < w; i++) dst[i] = (double)p[i];
			} else {
				for (size_t i = 0; i < w; i++) dst[i] = (double)p[i] * iv->slope + iv->inter;
			}
			return;
		}
		case DT_UINT8: {
			const uint8_t *p = (const uint8_t *)iv->data + off;
			if (!iv->scaled) {
				for (size_t i = 0; i < w; i++) dst[i] = (double)p[i];
			} else {
				for (size_t i = 0; i < w; i++) dst[i] = (double)p[i] * iv->slope + iv->inter;
			}
			return;
		}
		case DT_INT8: {
			const int8_t *p = (const int8_t *)iv->data + off;
			if (!iv->scaled) {
				for (size_t i = 0; i < w; i++) dst[i] = (double)p[i];
			} else {
				for (size_t i = 0; i < w; i++) dst[i] = (double)p[i] * iv->slope + iv->inter;
			}
			return;
		}
		case DT_INT16: {
			const int16_t *p = (const int16_t *)iv->data + off;
			if (!iv->scaled) {
				for (size_t i = 0; i < w; i++) dst[i] = (double)p[i];
			} else {
				for (size_t i = 0; i < w; i++) dst[i] = (double)p[i] * iv->slope + iv->inter;
			}
			return;
		}
		case DT_UINT16: {
			const uint16_t *p = (const uint16_t *)iv->data + off;
			if (!iv->scaled) {
				for (size_t i = 0; i < w; i++) dst[i] = (double)p[i];
			} else {
				for (size_t i = 0; i < w; i++) dst[i] = (double)p[i] * iv->slope + iv->inter;
			}
			return;
		}
		case DT_INT32: {
			const int32_t *p = (const int32_t *)iv->data + off;
			if (!iv->scaled) {
				for (size_t i = 0; i < w; i++) dst[i] = (double)p[i];
			} else {
				for (size_t i = 0; i < w; i++) dst[i] = (double)p[i] * iv->slope + iv->inter;
			}
			return;
		}
		case DT_UINT32: {
			const uint32_t *p = (const uint32_t *)iv->data + off;
			if (!iv->scaled) {
				for (size_t i = 0; i < w; i++) dst[i] = (double)p[i];
			} else {
				for (size_t i = 0; i < w; i++) dst[i] = (double)p[i] * iv->slope + iv->inter;
			}
			return;
		}
		case DT_INT64: {
			const int64_t *p = (const int64_t *)iv->data + off;
			if (!iv->scaled) {
				for (size_t i = 0; i < w; i++) dst[i] = (double)p[i];
			} else {
				for (size_t i = 0; i < w; i++) dst[i] = (double)p[i] * iv->slope + iv->inter;
			}
			return;
		}
		case DT_UINT64: {
			const uint64_t *p = (const uint64_t *)iv->data + off;
			if (!iv->scaled) {
				for (size_t i = 0; i < w; i++) dst[i] = (double)p[i];
			} else {
				for (size_t i = 0; i < w; i++) dst[i] = (double)p[i] * iv->slope + iv->inter;
			}
			return;
		}
		default:
			for (size_t i = 0; i < w; i++) dst[i] = calc_expr_nan();
			return;
	}
}

static void calc_write_chunk(void *out_data, int out_dt, nvox_t off,
                             size_t w, const double *src) {
	if (out_dt == DT_FLOAT64) {
		memcpy((double *)out_data + (size_t)off, src, w * sizeof(double));
	} else {
		float *dst = (float *)out_data + (size_t)off;
		for (size_t i = 0; i < w; i++)
			dst[i] = (float)src[i];
	}
}

/* Shared parallel chunked evaluator used by both --calc and -calc.
 * Deterministic across OpenMP thread counts: each chunk owns disjoint output slices
 * and its own thread-local calc_ctx_t + chunk buffers.
 */
static int calc_run_engine(const calc_program_t *prog,
                           const calc_input_view_t *views, int n_inputs,
                           nvox_t nvox3d, nvox_t max_nt,
                           int out_dt,
                           void *primary_data,
                           void *const *extra_datas, const int *out_slots, size_t n_extra_outs,
                           const calc_eval_opts_t *opts, int eval_width,
                           const char *who) {
	int chunk_w = eval_width;
	if (chunk_w < 1) chunk_w = CALC_DEFAULT_EVAL_WIDTH;
	if (chunk_w > CALC_MAX_EVAL_WIDTH) chunk_w = CALC_MAX_EVAL_WIDTH;
	if (nvox3d < (nvox_t)chunk_w) chunk_w = (int)nvox3d;

	/* Overflow check per-thread chunk slabs before entering OpenMP region. */
	size_t in_slab_elems = 0, in_slab_bytes = 0, in_ptrs_bytes = 0;
	if (nii_mul_size((size_t)n_inputs, (size_t)chunk_w, &in_slab_elems) ||
	    nii_mul_size(in_slab_elems, sizeof(double), &in_slab_bytes) ||
	    nii_mul_size((size_t)n_inputs, sizeof(double *), &in_ptrs_bytes)) {
		printfx("%s: chunk buffer size overflow\n", who);
		return 1;
	}
	size_t extra_slab_elems = 0, extra_slab_bytes = 0, bind_bytes = 0;
	if (n_extra_outs > 0) {
		if (nii_mul_size(n_extra_outs, (size_t)chunk_w, &extra_slab_elems) ||
		    nii_mul_size(extra_slab_elems, sizeof(double), &extra_slab_bytes) ||
		    nii_mul_size(n_extra_outs, sizeof(calc_out_binding_t), &bind_bytes)) {
			printfx("%s: output chunk buffer size overflow\n", who);
			return 1;
		}
	}

	int64_t chunks_per_vol = ((int64_t)nvox3d + (int64_t)chunk_w - 1) / (int64_t)chunk_w;
	int64_t total_chunks = (int64_t)max_nt * chunks_per_vol;
	int has_primary = (primary_data != NULL);
	int oom = 0;
	int eval_err = 0;
	int have_err_msg = 0;
	char first_err[CALC_ERR_BUF_SIZE];
	first_err[0] = '\0';

#ifdef _OPENMP
#pragma omp parallel reduction(| : oom, eval_err)
#endif
	{
		calc_ctx_t *ctx = calc_ctx_create(prog, (size_t)chunk_w, opts);
		double **in_ptrs = (double **)malloc(in_ptrs_bytes);
		double *in_slab = (double *)malloc(in_slab_bytes);
		double *primary_buf = has_primary ? (double *)malloc((size_t)chunk_w * sizeof(double)) : NULL;
		double *extra_slab = (n_extra_outs > 0) ? (double *)malloc(extra_slab_bytes) : NULL;
		calc_out_binding_t *bindings = (n_extra_outs > 0) ? (calc_out_binding_t *)malloc(bind_bytes) : NULL;
		int local_ok = (ctx != NULL && in_ptrs != NULL && in_slab != NULL &&
		                (!has_primary || primary_buf != NULL) &&
		                (n_extra_outs == 0 || (extra_slab != NULL && bindings != NULL)));
		if (!local_ok) {
			oom = 1;
		} else {
			for (int k = 0; k < n_inputs; k++)
				in_ptrs[k] = in_slab + (size_t)k * (size_t)chunk_w;
			for (size_t m = 0; m < n_extra_outs; m++) {
				bindings[m].sym_slot = out_slots[m];
				bindings[m].dst = extra_slab + m * (size_t)chunk_w;
			}
		}

		char local_err[CALC_ERR_BUF_SIZE];
		int local_failed = 0;

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
		for (int64_t ci = 0; ci < total_chunks; ci++) {
			if (!local_ok || local_failed)
				continue;
			nvox_t t = (nvox_t)(ci / chunks_per_vol);
			nvox_t v = (nvox_t)(ci % chunks_per_vol) * (nvox_t)chunk_w;
			size_t w = (size_t)((nvox3d - v < (nvox_t)chunk_w) ? (nvox3d - v) : (nvox_t)chunk_w);
			for (int k = 0; k < n_inputs; k++)
				calc_read_chunk(&views[k], t, v, w, in_ptrs[k]);

			nvox_t out_off = t * nvox3d + v;
			calc_ctx_set_voxel_offset(ctx, (uint64_t)out_off);

			local_err[0] = '\0';
			calc_status_t st = calc_eval_chunk(ctx, w,
			                                   (const double *const *)in_ptrs,
			                                   primary_buf,
			                                   bindings, n_extra_outs,
			                                   local_err, sizeof(local_err));
			if (st != CALC_OK) {
				local_failed = 1;
				eval_err = 1;
#ifdef _OPENMP
#pragma omp critical(niimath_calc_err_capture)
#endif
				{
					if (!have_err_msg) {
						snprintf(first_err, sizeof(first_err), "%s",
						         local_err[0] ? local_err : "expression evaluation failed");
						have_err_msg = 1;
					}
				}
				continue;
			}

			if (has_primary)
				calc_write_chunk(primary_data, out_dt, out_off, w, primary_buf);
			for (size_t m = 0; m < n_extra_outs; m++)
				calc_write_chunk(extra_datas[m], out_dt, out_off, w, bindings[m].dst);
		}

		free(bindings);
		free(extra_slab);
		free(primary_buf);
		free(in_slab);
		free(in_ptrs);
		calc_ctx_free(ctx);
	}

	if (oom) {
		printfx("%s: out of memory allocating per-thread evaluation buffers\n", who);
		return 1;
	}
	if (eval_err) {
		printfx("%s: %s\n", who, first_err[0] ? first_err : "expression evaluation failed");
		return 1;
	}
	return 0;
}

/* ---------- Pipeline helpers: nifti_calc_f32 / nifti_calc_f64 ---------- */

static int calc_pipeline_impl(nifti_image *nim, int expected_dt,
                              const char *expr,
                              nifti_image *const *extra_imgs, int n_extra,
                              const calc_eval_opts_t *opts, int eval_width) {
	calc_input_view_t *views = NULL;
	calc_program_t *prog = NULL;
	void *out_data = NULL;
	int rc = 1;

	if (!nim || !nim->data || !expr || n_extra < 0 || (n_extra > 0 && !extra_imgs)) {
		printfx("-calc: invalid arguments\n");
		goto cleanup;
	}
	if (nim->datatype != expected_dt) {
		printfx("-calc: unexpected working datatype %d (expected %d)\n", nim->datatype, expected_dt);
		goto cleanup;
	}

	calc_eval_opts_t local_opts;
	if (opts) {
		local_opts = *opts;
	} else {
		calc_eval_opts_init(&local_opts);
	}

	int eff_width = eval_width;
	if (eff_width == 0) eff_width = CALC_DEFAULT_EVAL_WIDTH;
	if (eff_width < 1 || eff_width > CALC_MAX_EVAL_WIDTH) {
		printfx("-calc: eval_width must be in 1..%d (got %d)\n", CALC_MAX_EVAL_WIDTH, eval_width);
		goto cleanup;
	}

	if (nii_reject_5d(nim, "-calc"))
		goto cleanup;
	nvox_t nvox3d = 0;
	if (nii_nvox3d(nim, &nvox3d)) {
		printfx("-calc: invalid or unsupported voxel dimensions\n");
		goto cleanup;
	}
	nvox_t nt0 = (nvox_t)(nim->nvox / nvox3d);
	nvox_t max_nt = nt0;
	const nifti_image *first_4d = (nt0 > 1) ? nim : NULL;

	if (n_extra > INT_MAX - 1) {
		printfx("-calc: too many input images\n");
		goto cleanup;
	}
	int n_inputs = 1 + n_extra;
	views = (calc_input_view_t *)malloc((size_t)n_inputs * sizeof(calc_input_view_t));
	if (!views) {
		printfx("-calc: out of memory\n");
		goto cleanup;
	}
	calc_init_input_view(&views[0], nim, nvox3d, nt0);

	for (int k = 0; k < n_extra; k++) {
		const nifti_image *ek = extra_imgs[k];
		if (!ek || !ek->data) {
			printfx("-calc: extra input A[%d] is NULL\n", k + 1);
			goto cleanup;
		}
		if (!calc_is_supported_scalar_dt(ek->datatype)) {
			printfx("-calc: extra input A[%d] has unsupported datatype %d (scalar integer/float required)\n",
			        k + 1, ek->datatype);
			goto cleanup;
		}
		if (nii_reject_5d(ek, "-calc"))
			goto cleanup;
		nvox_t ek_nvox3d = 0;
		if (nii_nvox3d(ek, &ek_nvox3d)) {
			printfx("-calc: extra input A[%d] has invalid or unsupported voxel dimensions\n", k + 1);
			goto cleanup;
		}
		if (ek->nx != nim->nx || ek->ny != nim->ny || ek->nz != nim->nz) {
			printfx("** Attempted to process images of different sizes %lldx%lldx%lld vs %lldx%lldx%lld\n",
			        (long long)nim->nx, (long long)nim->ny, (long long)nim->nz,
			        (long long)ek->nx, (long long)ek->ny, (long long)ek->nz);
			goto cleanup;
		}
		nvox_t ntk = (nvox_t)(ek->nvox / ek_nvox3d);
		if (ntk != 1) {
			if (max_nt == 1) {
				max_nt = ntk;
				first_4d = ek;
			} else if (ntk != max_nt) {
				printfx("-calc: incompatible volume count in A[%d] (%lld vs %lld)\n",
				        k + 1, (long long)ntk, (long long)max_nt);
				goto cleanup;
			}
		}
		float disp_mm = max_displacement_mm(nim, ek);
		if (!(disp_mm >= 0.0f && disp_mm <= 0.5f)) {
			printfx("WARNING:: Inconsistent orientations for individual images in pipeline! (%gmm)\n", disp_mm);
			printfx(" Will use voxel-based orientation which is probably incorrect - *PLEASE CHECK*!\n");
		}
		calc_init_input_view(&views[k + 1], ek, nvox3d, ntk);
	}

	char errbuf[CALC_ERR_BUF_SIZE];
	errbuf[0] = '\0';
	prog = calc_compile(expr, n_inputs, 1 /* require scalar */, errbuf, sizeof(errbuf));
	if (!prog) {
		printfx("-calc: %s\n", errbuf[0] ? errbuf : "failed to compile expression");
		goto cleanup;
	}
	if (local_opts.debug) {
		char *dump = calc_program_dump(prog);
		if (dump) {
			printfx("-calc AST:\n%s\n", dump);
			free(dump);
		}
	}

	/* Compute in place when output volume count matches nim (zero extra full-image copy,
	 * crucial for huge images and WASM); allocate a new 4D buffer when expanding 3D -> 4D. */
	void *dst_data = nim->data;
	int expanded_4d = (max_nt > nt0);
	nvox_t nvox_out = 0;
	if (expanded_4d) {
		if (nvox3d > NVOX_MAX / max_nt) {
			printfx("-calc: expanded 4D image exceeds supported voxel count\n");
			goto cleanup;
		}
		nvox_out = nvox3d * max_nt;
		size_t elem_size = (expected_dt == DT_FLOAT64) ? sizeof(double) : sizeof(float);
		size_t out_bytes = 0;
		if (nii_mul_size((size_t)nvox_out, elem_size, &out_bytes)) {
			printfx("-calc: output allocation size overflow\n");
			goto cleanup;
		}
		out_data = malloc(out_bytes);
		if (!out_data) {
			printfx("-calc: out of memory allocating 4D output buffer\n");
			goto cleanup;
		}
		dst_data = out_data;
	}

	if (calc_run_engine(prog, views, n_inputs, nvox3d, max_nt,
	                    expected_dt, dst_data, NULL, NULL, 0,
	                    &local_opts, eff_width, "-calc") != 0)
		goto cleanup;

	if (expanded_4d) {
		free(nim->data);
		nim->data = out_data;
		out_data = NULL;
		nim->nt = max_nt;
		nim->dim[4] = max_nt;
		if (nim->ndim < 4) {
			nim->ndim = 4;
			nim->dim[0] = 4;
		}
		nim->nvox = (int64_t)nvox_out;
		if (first_4d && first_4d->dt > 0.0) {
			nim->dt = first_4d->dt;
			nim->pixdim[4] = first_4d->dt;
			nim->time_units = first_4d->time_units;
		}
	}

	rc = 0;

cleanup:
	free(out_data);
	calc_program_free(prog);
	free(views);
	return rc;
}

int nifti_calc_f32(nifti_image *nim, const char *expr,
                   nifti_image *const *extra_imgs, int n_extra,
                   const calc_eval_opts_t *opts, int eval_width) {
	return calc_pipeline_impl(nim, DT_FLOAT32, expr, extra_imgs, n_extra, opts, eval_width);
}

int nifti_calc_f64(nifti_image *nim, const char *expr,
                   nifti_image *const *extra_imgs, int n_extra,
                   const calc_eval_opts_t *opts, int eval_width) {
	return calc_pipeline_impl(nim, DT_FLOAT64, expr, extra_imgs, n_extra, opts, eval_width);
}

/* ---------- Standalone CLI: niimath --calc ---------- */

static void calc_usage(void) {
	printfx("Usage:\n");
	printfx("  niimath --calc [options] -expression <expr> <in1> [<in2> ...] <out>\n");
	printfx("  niimath --calc [options] -expression <expr> -outfile <sym> <out1> [...] <in1> [<in2> ...]\n");
	printfx("\n");
	printfx("Expression options (one required):\n");
	printfx("  -expression, -expr, -e <str>  Inline minccalc-style expression (A[0], A[1], ...)\n");
	printfx("  -expfile <file>               Read expression from file ('-' = stdin; leading '#' lines ignored)\n");
	printfx("\n");
	printfx("Input / output options:\n");
	printfx("  -outfile <sym> <path>         Write assigned scalar variable <sym> to <path> (repeatable; all positionals become inputs)\n");
	printfx("  -filelist <file>              Read input filenames one per line ('-' = stdin; mutually exclusive with positional inputs)\n");
	printfx("  -check_dimensions             Require matching spatial grids across inputs (default; <= 0.001 mm)\n");
	printfx("  -nocheck_dimensions           Skip spatial transform check (still requires matching nx,ny,nz and compatible nt)\n");
	printfx("  -clobber / -noclobber         Allow (default) or refuse overwriting existing output file(s)\n");
	printfx("  -copy_header / -nocopy_header Preserve or clear non-geometry header metadata (default: copy for 1 input, clear for >1)\n");
	printfx("\n");
	printfx("NaN / illegal-operation options:\n");
	printfx("  -propagate_nan                NaN propagates through sum/prod/avg/std/median/perc (default)\n");
	printfx("  -ignore_nan                   Ignore NaN elements in sum/prod/avg/std/median/perc\n");
	printfx("  -nan                          Illegal operations yield NaN (default)\n");
	printfx("  -zero                         Illegal operations yield 0\n");
	printfx("  -illegal_value <val>          Illegal operations yield <val> (number or 'nan')\n");
	printfx("\n");
	printfx("Datatype, compression, and execution options:\n");
	printfx("  -dt <float|double>            Working/default output precision (default: float; expressions always evaluate in double)\n");
	printfx("  -odt <type>[+]                Output datatype: char short ushort int float double input input_force ('+' scales integer range)\n");
	printfx("  -gz <0|1|-1>                  NIfTI gzip mode (0=uncompressed, 1=compressed, -1=FSLOUTPUTTYPE)\n");
	printfx("  -p <threads>                  OpenMP thread count (0 = all available)\n");
	printfx("  -seed <n>                     PRNG seed for rand()/randn() (non-negative number; default 1)\n");
	printfx("  -eval_width <n>               Voxels evaluated per chunk (1..%d; default %d)\n",
	        CALC_MAX_EVAL_WIDTH, CALC_DEFAULT_EVAL_WIDTH);
	printfx("  -debug                        Print compiled expression AST to stderr\n");
	printfx("  -quiet / -verbose             Control informational output\n");
	printfx("  -help, --help                 Show this help message\n");
	printfx("\n");
	printfx("Built-in functions:\n");
	printfx("  Math:     sqrt abs exp log log10 pow sin cos tan asin acos atan atan2 sinh cosh tanh\n");
	printfx("            floor ceil round trunc sqr recip mod rem clamp segment\n");
	printfx("  Mask/NaN: thr uthr bin binv mas nan nanm isnan isinf isfinite\n");
	printfx("  Imaging:  h2c c2h ztop ztopc ptoz ptozc\n");
	printfx("  Random:   rand() randn() (deterministic per voxel, seeded by -seed)\n");
	printfx("  Vectors:  len sum prod avg std median perc(V,p) max min imax imin\n");
	printfx("            (min, max, std, median also accept multiple scalar arguments)\n");
}

static char *calc_read_text_file(const char *path, const char *what, size_t *out_len) {
	FILE *fp = NULL;
	int close_fp = 0;
	char *buf = NULL;
	size_t cap = 4096;
	size_t len = 0;

	if (!strcmp(path, "-")) {
		fp = stdin;
	} else {
		fp = fopen(path, "rb");
		if (!fp) {
			printfx("--calc: unable to open %s '%s'\n", what, path);
			return NULL;
		}
		close_fp = 1;
	}

	buf = (char *)malloc(cap);
	if (!buf) {
		printfx("--calc: out of memory reading %s '%s'\n", what, path);
		if (close_fp) fclose(fp);
		return NULL;
	}

	for (;;) {
		if (cap - len < 1024) {
			if (cap >= CALC_MAX_TEXT_BYTES + 1) {
				printfx("--calc: %s '%s' exceeds maximum size (%zu bytes)\n",
				        what, path, CALC_MAX_TEXT_BYTES);
				free(buf);
				if (close_fp) fclose(fp);
				return NULL;
			}
			size_t new_cap = cap * 2;
			if (new_cap > CALC_MAX_TEXT_BYTES + 1)
				new_cap = CALC_MAX_TEXT_BYTES + 1;
			char *nb = (char *)realloc(buf, new_cap);
			if (!nb) {
				printfx("--calc: out of memory reading %s '%s'\n", what, path);
				free(buf);
				if (close_fp) fclose(fp);
				return NULL;
			}
			buf = nb;
			cap = new_cap;
		}
		size_t avail = cap - len - 1;
		size_t got = fread(buf + len, 1, avail, fp);
		len += got;
		if (got < avail) {
			if (ferror(fp)) {
				printfx("--calc: read error on %s '%s'\n", what, path);
				free(buf);
				if (close_fp) fclose(fp);
				return NULL;
			}
			break;
		}
	}

	if (close_fp) fclose(fp);
	buf[len] = '\0';
	if (memchr(buf, '\0', len) != NULL) {
		printfx("--calc: %s '%s' contains embedded NUL bytes (expected plain text)\n", what, path);
		free(buf);
		return NULL;
	}
	if (out_len) *out_len = len;
	return buf;
}

static int calc_load_filelist(const char *path, calc_strvec_t *out) {
	size_t len = 0;
	char *text = calc_read_text_file(path, "-filelist", &len);
	if (!text) return 1;

	char *p = text;
	while (*p) {
		char *nl = strchr(p, '\n');
		char *line_end = nl ? nl : (p + strlen(p));
		while (p < line_end && (*p == ' ' || *p == '\t' || *p == '\r'))
			p++;
		char *trim_end = line_end;
		while (trim_end > p && (trim_end[-1] == ' ' || trim_end[-1] == '\t' || trim_end[-1] == '\r'))
			trim_end--;
		if (trim_end > p) {
			size_t slen = (size_t)(trim_end - p);
			char *copy = (char *)malloc(slen + 1);
			if (!copy) {
				printfx("--calc: out of memory parsing -filelist '%s'\n", path);
				free(text);
				return 1;
			}
			memcpy(copy, p, slen);
			copy[slen] = '\0';
			if (calc_strvec_push(out, copy)) {
				free(copy);
				printfx("--calc: out of memory parsing -filelist '%s'\n", path);
				free(text);
				return 1;
			}
		}
		if (!nl) break;
		p = nl + 1;
	}

	free(text);
	if (out->count == 0) {
		printfx("--calc: -filelist '%s' contains no input filenames\n", path);
		return 1;
	}
	return 0;
}

static int calc_file_exists(const char *path) {
	if (!path || !*path) return 0;
	FILE *f = fopen(path, "rb");
	if (f) {
		fclose(f);
		return 1;
	}
	return 0;
}

/* Check whether saving to `out_path` under `gzMode` / `FSLOUTPUTTYPE` would overwrite
 * an existing file. Mirrors nifti_save()'s extension resolution in core.c. */
static int calc_check_noclobber(const char *out_path, gzModes gzMode) {
	if (!out_path || !strcmp(out_path, "-"))
		return 0;
	if (calc_file_exists(out_path)) {
		printfx("--calc: output file '%s' already exists (use -clobber to overwrite)\n", out_path);
		return 1;
	}

	const char *ext = nifti_find_file_extension(out_path);
	size_t stem_len = strlen(out_path) - (ext ? strlen(ext) : 0);
	char *hpath = (char *)malloc(stem_len + 16);
	char *ipath = (char *)malloc(stem_len + 16);
	if (!hpath || !ipath) {
		free(hpath);
		free(ipath);
		printfx("--calc: out of memory checking output filename\n");
		return 1;
	}
	memcpy(hpath, out_path, stem_len);
	hpath[stem_len] = '\0';
	memcpy(ipath, out_path, stem_len);
	ipath[stem_len] = '\0';

	const char *fot = getenv("FSLOUTPUTTYPE");
	int isZst = 0;
	int isGz = 0;
	int isPair = (fot != NULL && strstr(fot, "PAIR") != NULL);
#ifdef HAVE_ZSTD
	if (fot != NULL && strstr(fot, "ZST") != NULL)
		isZst = 1;
#endif
#ifdef HAVE_ZLIB
	if (!isZst && (fot == NULL || strstr(fot, "GZ") != NULL))
		isGz = 1;
	if (gzMode == GZ_FALSE)
		isGz = 0;
	if (gzMode == GZ_TRUE)
		isGz = 1;
#else
	(void)gzMode;
#endif

	if (isPair) {
		strcat(hpath, ".hdr");
		strcat(ipath, ".img");
		if (isGz)
			strcat(ipath, ".gz");
	} else {
		strcat(hpath, ".nii");
		if (isZst)
			strcat(hpath, ".zst");
		else if (isGz)
			strcat(hpath, ".gz");
		ipath[0] = '\0';
	}

	int clash = 0;
	if (calc_file_exists(hpath)) {
		printfx("--calc: output file '%s' already exists (use -clobber to overwrite)\n", hpath);
		clash = 1;
	} else if (ipath[0] && calc_file_exists(ipath)) {
		printfx("--calc: output file '%s' already exists (use -clobber to overwrite)\n", ipath);
		clash = 1;
	}
	free(hpath);
	free(ipath);
	return clash;
}

/* Range-preserving integer scaling for "-odt char+/short+/ushort+/int+".
 * Mirrors coreFLT.c:nifti_odt_scale() for both float32 and float64 working buffers,
 * using strict-FP calc_expr_isfinite() for finiteness checks.
 */
static void calc_odt_scale(nifti_image *nim, int dtOut, float *slope, float *inter) {
	const nvox_t nvox = (nvox_t)nim->nvox;
	const int is_f64 = (nim->datatype == DT_FLOAT64);
	float *f32 = is_f64 ? NULL : (float *)nim->data;
	double *f64 = is_f64 ? (double *)nim->data : NULL;
	double mn = DBL_MAX, mx = -DBL_MAX, tmin = 0.0, tmax = 255.0, s, b;
	int integral = 1;

	*slope = 1.0f;
	*inter = 0.0f;

	for (nvox_t i = 0; i < nvox; i++) {
		double v = is_f64 ? f64[i] : (double)f32[i];
		if (!calc_expr_isfinite(v)) {
			if (is_f64) f64[i] = 0.0;
			else f32[i] = 0.0f;
			continue;
		}
		if (v < mn) mn = v;
		if (v > mx) mx = v;
		if (v != floor(v)) integral = 0;
	}
	if (mn > mx || mn == mx) return;

	if (dtOut == DT_INT16) {
		tmin = INT16_MIN;
		tmax = INT16_MAX;
	} else if (dtOut == DT_UINT16) {
		tmax = UINT16_MAX;
	} else if (dtOut == DT_INT32) {
		tmax = is_f64 ? (double)INT32_MAX : 16777215.0;
		tmin = -tmax;
	}
	if (integral && mn >= tmin && mx <= tmax)
		return;

	if (tmin < 0.0 || mn >= 0.0) {
		b = 0.0;
		s = ((-mn > mx) ? -mn : mx) / ((tmin < 0.0 && -mn > mx) ? -tmin : tmax);
	} else {
		b = mn;
		s = (mx - mn) / tmax;
	}
	for (nvox_t i = 0; i < nvox; i++) {
		double v = is_f64 ? f64[i] : (double)f32[i];
		double c = floor((v - b) / s + 0.5);
		if (c < tmin) c = tmin;
		if (c > tmax) c = tmax;
		if (is_f64) f64[i] = c;
		else f32[i] = (float)c;
	}
	*slope = (float)s;
	*inter = (float)b;
}

static int calc_parse_odt_spec(const char *spec, int *dtOut, int *odtIsInput,
                               int *odtInputForce, int *odtScaled) {
	if (!spec || !*spec)
		return 1;
	size_t len = strlen(spec);
	if (len >= 32)
		return 1;
	char buf[32];
	memcpy(buf, spec, len + 1);
	*odtScaled = 0;
	*odtIsInput = 0;
	*odtInputForce = 0;
	if (len > 1 && buf[len - 1] == '+') {
		*odtScaled = 1;
		buf[len - 1] = '\0';
	}
	if (!strcmp(buf, "double")) *dtOut = DT_FLOAT64;
	else if (!strcmp(buf, "float") || !strcmp(buf, "flt")) *dtOut = DT_FLOAT32;
	else if (!strcmp(buf, "int")) *dtOut = DT_INT32;
	else if (!strcmp(buf, "short")) *dtOut = DT_INT16;
	else if (!strcmp(buf, "ushort")) *dtOut = DT_UINT16;
	else if (!strcmp(buf, "char")) *dtOut = DT_UINT8;
	else if (!strcmp(buf, "input")) *odtIsInput = 1;
	else if (!strcmp(buf, "input_force")) { *odtIsInput = 1; *odtInputForce = 1; }
	else return 1;
	return 0;
}

static int calc_check_same_grid(const nifti_image *a, const nifti_image *b,
                                const char *name_a, const char *name_b) {
	float disp = max_displacement_mm(a, b);
	if (!(disp >= 0.0f && disp <= 0.001f)) {
		printfx("--calc: spatial grid mismatch between '%s' and '%s' (max corner displacement %g mm; use -nocheck_dimensions to override)\n",
		        name_a, name_b, disp);
		return 1;
	}
	/* Single-slice axes (dim == 1) have zero corner extent along that axis; verify voxel spacing directly. */
	if (a->nx == 1 || a->ny == 1 || a->nz == 1) {
		double fa = xyz_units_to_mm(a->xyz_units);
		double fb = xyz_units_to_mm(b->xyz_units);
		double ddx = fabs(a->dx * fa - b->dx * fb);
		double ddy = fabs(a->dy * fa - b->dy * fb);
		double ddz = fabs(a->dz * fa - b->dz * fb);
		if (!(ddx <= 0.001 && ddy <= 0.001 && ddz <= 0.001)) {
			printfx("--calc: voxel spacing mismatch between '%s' and '%s' (use -nocheck_dimensions to override)\n",
			        name_a, name_b);
			return 1;
		}
	}
	return 0;
}

static int calc_save_one_output(nifti_image *tmpl, void **pdata,
                                int work_dt, int dtOut, int odtScaled,
                                const in_hdr *ihdr0, const char *out_path,
                                gzModes gzMode) {
	in_hdr ihdr = *ihdr0;
	tmpl->data = *pdata;
	*pdata = NULL;
	tmpl->datatype = work_dt;
	tmpl->nbyper = (work_dt == DT_FLOAT64) ? 8 : 4;
	tmpl->scl_slope = 1.0;
	tmpl->scl_inter = 0.0;

	float odtSlope = 1.0f, odtInter = 0.0f;
	if (odtScaled)
		calc_odt_scale(tmpl, dtOut, &odtSlope, &odtInter);

	if (nifti_image_change_datatype(tmpl, dtOut, &ihdr) != 0) {
		printfx("--calc: failed to convert output '%s' to datatype %d\n", out_path, dtOut);
		free(tmpl->data);
		tmpl->data = NULL;
		return 1;
	}
	tmpl->scl_slope = odtSlope;
	tmpl->scl_inter = odtInter;

	if (nifti_set_filenames(tmpl, out_path, 0, 1)) {
		printfx("--calc: invalid output filename '%s'\n", out_path);
		free(tmpl->data);
		tmpl->data = NULL;
		return 1;
	}
	int rc = nifti_save(tmpl, "", gzMode);
	free(tmpl->data);
	tmpl->data = NULL;
	return rc;
}

int niimath_calc_main(int argc, char *argv[]) {
	/* Hoist every heap-owned pointer above all `goto cleanup` jumps. */
	calc_strvec_t pos_args = {NULL, 0, 0};
	calc_strvec_t filelist_entries = {NULL, 0, 0};
	calc_strvec_t out_syms = {NULL, 0, 0};
	calc_strvec_t out_paths = {NULL, 0, 0};
	char *expfile_expr = NULL;
	calc_program_t *prog = NULL;
	int *out_slots = NULL;
	nifti_image **in_nims = NULL;
	nifti_image *pref_ref = NULL;
	int n_loaded = 0;
	calc_input_view_t *views = NULL;
	void *primary_data = NULL;
	void **extra_datas = NULL;
	size_t n_extra_alloc = 0;
	int rc = EXIT_FAILURE;

	if (argc <= 2) {
		calc_usage();
		return EXIT_SUCCESS;
	}

	const char *expr_inline = NULL;
	const char *expfile = NULL;
	const char *filelist = NULL;
	int check_dims = 1;
	int clobber = 1;
	int copy_header = -1; /* -1 = auto (1 for single input, 0 for multiple) */
	int eval_width = CALC_DEFAULT_EVAL_WIDTH;
	int dtCalc = DT_FLOAT32;
	int odt_specified = 0;
	int dtOut = DT_FLOAT32;
	int odtIsInput = 0;
	int odtInputForce = 0;
	int odtScaled = 0;
	gzModes gzMode = GZ_ENVIRONMENT;
	int p_specified = 0;
	int n_threads = 0;
	int quiet = 0;
	int verbose = 0;
	int stop_opts = 0;
	calc_eval_opts_t opts;
	calc_eval_opts_init(&opts);

#ifdef _OPENMP
	const int max_omp_threads = omp_get_max_threads();
	omp_set_max_active_levels(1);
#endif

	for (int i = 2; i < argc; i++) {
		const char *a = argv[i];
		if (!stop_opts && !strcmp(a, "--")) {
			stop_opts = 1;
			continue;
		}
		if (stop_opts || a[0] != '-' || a[1] == '\0') {
			/* Positional filename (including standalone '-'). */
			if (calc_strvec_push(&pos_args, argv[i])) {
				printfx("--calc: out of memory parsing arguments\n");
				goto cleanup;
			}
			continue;
		}
		if (!strcmp(a, "-h") || !strcmp(a, "-help") || !strcmp(a, "--help")) {
			calc_usage();
			rc = EXIT_SUCCESS;
			goto cleanup;
		} else if (!strcmp(a, "-expression") || !strcmp(a, "-expr") ||
		           !strcmp(a, "-e") || !strcmp(a, "--expression")) {
			if (i + 1 >= argc) {
				printfx("--calc: %s requires an expression string\n", a);
				goto cleanup;
			}
			expr_inline = argv[++i];
		} else if (!strcmp(a, "-expfile") || !strcmp(a, "--expfile")) {
			if (i + 1 >= argc) {
				printfx("--calc: %s requires a filename\n", a);
				goto cleanup;
			}
			expfile = argv[++i];
		} else if (!strcmp(a, "-outfile") || !strcmp(a, "--outfile")) {
			if (i + 2 >= argc) {
				printfx("--calc: %s requires <symbol> <path>\n", a);
				goto cleanup;
			}
			if (calc_strvec_push(&out_syms, argv[i + 1]) ||
			    calc_strvec_push(&out_paths, argv[i + 2])) {
				printfx("--calc: out of memory parsing -outfile\n");
				goto cleanup;
			}
			i += 2;
		} else if (!strcmp(a, "-filelist") || !strcmp(a, "--filelist")) {
			if (i + 1 >= argc) {
				printfx("--calc: %s requires a filename\n", a);
				goto cleanup;
			}
			filelist = argv[++i];
		} else if (!strcmp(a, "-check_dimensions") || !strcmp(a, "--check_dimensions")) {
			check_dims = 1;
		} else if (!strcmp(a, "-nocheck_dimensions") || !strcmp(a, "--nocheck_dimensions")) {
			check_dims = 0;
		} else if (!strcmp(a, "-propagate_nan") || !strcmp(a, "--propagate_nan")) {
			opts.propagate_nan = 1;
		} else if (!strcmp(a, "-ignore_nan") || !strcmp(a, "--ignore_nan")) {
			opts.propagate_nan = 0;
		} else if (!strcmp(a, "-nan") || !strcmp(a, "--nan")) {
			opts.illegal_value = calc_expr_nan();
		} else if (!strcmp(a, "-zero") || !strcmp(a, "--zero")) {
			opts.illegal_value = 0.0;
		} else if (!strcmp(a, "-illegal_value") || !strcmp(a, "--illegal_value")) {
			if (i + 1 >= argc) {
				printfx("--calc: %s requires a numeric value (or 'nan')\n", a);
				goto cleanup;
			}
			double iv = 0.0;
			if (calc_parse_illegal_value(argv[++i], &iv)) {
				printfx("--calc: invalid -illegal_value '%s'\n", argv[i]);
				goto cleanup;
			}
			opts.illegal_value = iv;
		} else if (!strcmp(a, "-eval_width") || !strcmp(a, "--eval_width")) {
			if (i + 1 >= argc) {
				printfx("--calc: %s requires an integer\n", a);
				goto cleanup;
			}
			long v = 0;
			if (calc_parse_long(argv[++i], &v) || v < 1 || v > CALC_MAX_EVAL_WIDTH) {
				printfx("--calc: -eval_width must be an integer in 1..%d (got '%s')\n",
				        CALC_MAX_EVAL_WIDTH, argv[i]);
				goto cleanup;
			}
			eval_width = (int)v;
		} else if (!strcmp(a, "-dt") || !strcmp(a, "--dt")) {
			if (i + 1 >= argc) {
				printfx("--calc: %s requires 'float' or 'double'\n", a);
				goto cleanup;
			}
			const char *v = argv[++i];
			if (!strcmp(v, "float")) dtCalc = DT_FLOAT32;
			else if (!strcmp(v, "double")) dtCalc = DT_FLOAT64;
			else {
				printfx("--calc: -dt must be 'float' or 'double' (got '%s')\n", v);
				goto cleanup;
			}
		} else if (!strcmp(a, "-odt") || !strcmp(a, "--odt")) {
			if (i + 1 >= argc) {
				printfx("--calc: %s requires a datatype\n", a);
				goto cleanup;
			}
			const char *v = argv[++i];
			if (calc_parse_odt_spec(v, &dtOut, &odtIsInput, &odtInputForce, &odtScaled)) {
				printfx("--calc: unknown -odt datatype '%s' (supported: char short ushort int float double input input_force, optional '+' on integer types)\n", v);
				goto cleanup;
			}
			odt_specified = 1;
		} else if (!strcmp(a, "-gz") || !strcmp(a, "--gz")) {
			if (i + 1 >= argc) {
				printfx("--calc: %s requires 0, 1, or -1\n", a);
				goto cleanup;
			}
			long v = 0;
			if (calc_parse_long(argv[++i], &v)) {
				printfx("--calc: invalid -gz mode '%s'\n", argv[i]);
				goto cleanup;
			}
			if (v == 0) gzMode = GZ_FALSE;
			else if (v == 1) gzMode = GZ_TRUE;
			else gzMode = GZ_ENVIRONMENT;
		} else if (!strcmp(a, "-p") || !strcmp(a, "--p") ||
		           !strcmp(a, "-threads") || !strcmp(a, "--threads")) {
			if (i + 1 >= argc) {
				printfx("--calc: %s requires a non-negative integer\n", a);
				goto cleanup;
			}
			long v = 0;
			if (calc_parse_long(argv[++i], &v) || v < 0 || v > INT_MAX) {
				printfx("--calc: %s requires a non-negative integer (got '%s')\n", a, argv[i]);
				goto cleanup;
			}
			p_specified = 1;
			n_threads = (int)v;
		} else if (!strcmp(a, "-seed") || !strcmp(a, "--seed")) {
			if (i + 1 >= argc) {
				printfx("--calc: %s requires a non-negative numeric seed\n", a);
				goto cleanup;
			}
			uint64_t seed_val = 0;
			if (calc_parse_seed(argv[++i], &seed_val)) {
				printfx("--calc: invalid %s '%s' (expected non-negative number)\n", a, argv[i]);
				goto cleanup;
			}
			opts.rand_seed = seed_val;
		} else if (!strcmp(a, "-clobber") || !strcmp(a, "--clobber")) {
			clobber = 1;
		} else if (!strcmp(a, "-noclobber") || !strcmp(a, "--noclobber") ||
		           !strcmp(a, "-no_clobber") || !strcmp(a, "--no_clobber")) {
			clobber = 0;
		} else if (!strcmp(a, "-copy_header") || !strcmp(a, "--copy_header")) {
			copy_header = 1;
		} else if (!strcmp(a, "-nocopy_header") || !strcmp(a, "--nocopy_header")) {
			copy_header = 0;
		} else if (!strcmp(a, "-debug") || !strcmp(a, "--debug")) {
			opts.debug = 1;
		} else if (!strcmp(a, "-quiet") || !strcmp(a, "--quiet")) {
			quiet = 1;
			verbose = 0;
		} else if (!strcmp(a, "-verbose") || !strcmp(a, "--verbose")) {
			verbose = 1;
			quiet = 0;
		} else {
			printfx("--calc: unrecognized option '%s' (try 'niimath --calc --help')\n", a);
			goto cleanup;
		}
	}

	if (!expr_inline && !expfile) {
		printfx("--calc: missing expression (specify -expression <expr> or -expfile <file>)\n");
		goto cleanup;
	}
	if (expr_inline && expfile && !quiet) {
		printfx("--calc: both -expression and -expfile given; using -expression\n");
	}

	/* Resolve input/output lists before reading stdin so we can detect conflicting '-' uses. */
	int use_outfiles = (out_syms.count > 0);
	const char *primary_out = NULL;
	char **in_files = NULL;
	size_t n_inputs_sz = 0;

	if (filelist) {
		if (use_outfiles) {
			if (pos_args.count > 0) {
				printfx("--calc: -filelist cannot be combined with positional input files\n");
				goto cleanup;
			}
		} else {
			if (pos_args.count == 0) {
				printfx("--calc: missing output filename\n");
				goto cleanup;
			}
			if (pos_args.count > 1) {
				printfx("--calc: -filelist cannot be combined with positional input files\n");
				goto cleanup;
			}
			primary_out = pos_args.items[0];
		}
	} else {
		if (use_outfiles) {
			if (pos_args.count < 1) {
				printfx("--calc: requires at least one input image\n");
				goto cleanup;
			}
			in_files = pos_args.items;
			n_inputs_sz = pos_args.count;
		} else {
			if (pos_args.count < 2) {
				printfx("--calc: requires at least one input image and one output filename\n");
				goto cleanup;
			}
			in_files = pos_args.items;
			n_inputs_sz = pos_args.count - 1;
			primary_out = pos_args.items[pos_args.count - 1];
		}
	}

	/* Check stdin ('-') conflicts between -expfile, -filelist, and positional inputs. */
	int stdin_uses = 0;
	int use_expfile = (expr_inline == NULL && expfile != NULL);
	if (use_expfile && !strcmp(expfile, "-")) stdin_uses++;
	if (filelist && !strcmp(filelist, "-")) stdin_uses++;
	if (!filelist) {
		for (size_t k = 0; k < n_inputs_sz; k++) {
			if (!strcmp(in_files[k], "-")) stdin_uses++;
		}
	}
	if (stdin_uses > 1) {
		printfx("--calc: stdin ('-') can only be used for one input source\n");
		goto cleanup;
	}

	/* Check stdout ('-') conflicts across outputs. */
	if (use_outfiles) {
		int stdout_uses = 0;
		for (size_t m = 0; m < out_paths.count; m++) {
			if (!strcmp(out_paths.items[m], "-")) stdout_uses++;
		}
		if (stdout_uses > 1) {
			printfx("--calc: stdout ('-') cannot be used for multiple -outfile outputs\n");
			goto cleanup;
		}
	}

	/* Load -filelist now if requested, then re-verify stdin count against listed inputs. */
	if (filelist) {
		if (calc_load_filelist(filelist, &filelist_entries) != 0)
			goto cleanup;
		in_files = filelist_entries.items;
		n_inputs_sz = filelist_entries.count;
		for (size_t k = 0; k < n_inputs_sz; k++) {
			if (!strcmp(in_files[k], "-")) stdin_uses++;
		}
		if (stdin_uses > 1) {
			printfx("--calc: stdin ('-') can only be used for one input source\n");
			goto cleanup;
		}
	}

	if (n_inputs_sz == 0 || n_inputs_sz > (size_t)INT_MAX) {
		printfx("--calc: invalid number of input images (%zu)\n", n_inputs_sz);
		goto cleanup;
	}
	int n_inputs = (int)n_inputs_sz;

	/* Load & preprocess -expfile if needed. */
	const char *expr_src = expr_inline;
	if (use_expfile) {
		char *raw = calc_read_text_file(expfile, "-expfile", NULL);
		if (!raw) goto cleanup;
		expfile_expr = calc_preprocess_expfile(raw);
		free(raw);
		if (!expfile_expr) {
			printfx("--calc: out of memory preprocessing -expfile '%s'\n", expfile);
			goto cleanup;
		}
		expr_src = expfile_expr;
	}

	/* Compile expression and validate -outfile symbols BEFORE reading NIfTI payloads. */
	char errbuf[CALC_ERR_BUF_SIZE];
	errbuf[0] = '\0';
	prog = calc_compile(expr_src, n_inputs, use_outfiles ? 0 : 1, errbuf, sizeof(errbuf));
	if (!prog) {
		printfx("--calc: %s\n", errbuf[0] ? errbuf : "failed to compile expression");
		goto cleanup;
	}
	if (opts.debug) {
		char *dump = calc_program_dump(prog);
		if (dump) {
			printfx("--calc AST:\n%s\n", dump);
			free(dump);
		}
	}

	if (use_outfiles) {
		out_slots = (int *)malloc(out_syms.count * sizeof(int));
		if (!out_slots) {
			printfx("--calc: out of memory\n");
			goto cleanup;
		}
		for (size_t m = 0; m < out_syms.count; m++) {
			int slot = calc_program_find_output_symbol(prog, out_syms.items[m]);
			if (slot == -1) {
				printfx("--calc: -outfile symbol '%s' not found in expression\n", out_syms.items[m]);
				goto cleanup;
			} else if (slot == -2) {
				printfx("--calc: -outfile symbol '%s' is a vector; only scalar symbols can be written\n",
				        out_syms.items[m]);
				goto cleanup;
			} else if (slot == -3) {
				printfx("--calc: -outfile symbol '%s' is never assigned in expression\n",
				        out_syms.items[m]);
				goto cleanup;
			} else if (slot < 0) {
				printfx("--calc: invalid -outfile symbol '%s'\n", out_syms.items[m]);
				goto cleanup;
			}
			out_slots[m] = slot;
		}
	}

	/* Enforce -noclobber before loading large NIfTI payloads. */
	if (!clobber) {
		if (!use_outfiles) {
			if (calc_check_noclobber(primary_out, gzMode))
				goto cleanup;
		} else {
			for (size_t m = 0; m < out_paths.count; m++) {
				if (calc_check_noclobber(out_paths.items[m], gzMode))
					goto cleanup;
			}
		}
	}

	/* Apply -p thread setting. */
	if (p_specified) {
#ifdef _OPENMP
		int nt_set = (n_threads < 1) ? max_omp_threads : n_threads;
		omp_set_num_threads(nt_set);
		if (verbose)
			printfx("--calc: using %d thread(s)\n", nt_set);
#else
		(void)n_threads;
		if (!quiet)
			printfx("Warning: not compiled for OpenMP: '-p' ignored\n");
#endif
	}

	/* Header-only preflight on file-backed non-zst inputs to catch bad dims/oversize early. */
	in_nims = (nifti_image **)calloc((size_t)n_inputs, sizeof(nifti_image *));
	views = (calc_input_view_t *)malloc((size_t)n_inputs * sizeof(calc_input_view_t));
	if (!in_nims || !views) {
		printfx("--calc: out of memory\n");
		goto cleanup;
	}

	int64_t nx = 0, ny = 0, nz = 0;
	nvox_t nvox3d = 0;
	nvox_t nt0 = 1;
	nvox_t max_nt = 1;
	double first_4d_dt = 0.0;
	int first_4d_time_units = 0;

	const char *pref_ref_name = NULL;
	nvox_t pref_max_nt = 1;
	for (int k = 0; k < n_inputs; k++) {
		const char *fn = in_files[k];
		if (strcmp(fn, "-") != 0 && !calc_is_zst_name(fn)) {
			nifti_image *hdr = nifti_image_read(fn, 0);
			if (!hdr) {
				printfx("--calc: failed to read NIfTI header from '%s'\n", fn);
				goto cleanup;
			}
			int bad_hdr = 0;
			nvox_t h_nvox3d = 0;
			if (!calc_is_supported_scalar_dt(hdr->datatype)) {
				printfx("--calc: unsupported datatype %d in '%s' (scalar integer/float required)\n",
				        hdr->datatype, fn);
				bad_hdr = 1;
			} else if (nii_reject_5d(hdr, "--calc")) {
				bad_hdr = 1;
			} else if (nii_nvox3d(hdr, &h_nvox3d)) {
				printfx("--calc: '%s' exceeds supported size or has invalid dimensions\n", fn);
				bad_hdr = 1;
			} else {
				nvox_t h_nt = (nvox_t)(hdr->nvox / h_nvox3d);
				if (!pref_ref) {
					pref_ref = hdr;
					pref_ref_name = fn;
					pref_max_nt = h_nt;
					hdr = NULL;
				} else {
					if (hdr->nx != pref_ref->nx || hdr->ny != pref_ref->ny || hdr->nz != pref_ref->nz) {
						printfx("--calc: dimension mismatch between '%s' (%lldx%lldx%lld) and '%s' (%lldx%lldx%lld)\n",
						        pref_ref_name, (long long)pref_ref->nx, (long long)pref_ref->ny, (long long)pref_ref->nz,
						        fn, (long long)hdr->nx, (long long)hdr->ny, (long long)hdr->nz);
						bad_hdr = 1;
					} else if (h_nt != 1 && pref_max_nt != 1 && h_nt != pref_max_nt) {
						printfx("--calc: incompatible volume count between '%s' (%lld) and '%s' (%lld)\n",
						        pref_ref_name, (long long)pref_max_nt, fn, (long long)h_nt);
						bad_hdr = 1;
					} else if (check_dims && calc_check_same_grid(pref_ref, hdr, pref_ref_name, fn)) {
						bad_hdr = 1;
					} else if (h_nt > 1 && pref_max_nt == 1) {
						pref_max_nt = h_nt;
					}
				}
			}
			if (hdr) nifti_image_free(hdr);
			if (bad_hdr) goto cleanup;
		}
	}
	if (pref_ref) {
		nifti_image_free(pref_ref);
		pref_ref = NULL;
	}

	/* Load payloads and validate dimensions + geometry (also covers stdin/.zst and TOCTOU). */
	for (int k = 0; k < n_inputs; k++) {
		const char *fn = in_files[k];
		nifti_image *nim = nifti_image_read(fn, 1);
		if (!nim) {
			printfx("--calc: failed to read NIfTI image '%s'\n", fn);
			goto cleanup;
		}
		in_nims[k] = nim;
		n_loaded = k + 1;

		if (!calc_is_supported_scalar_dt(nim->datatype)) {
			printfx("--calc: unsupported datatype %d in '%s' (scalar integer/float required)\n",
			        nim->datatype, fn);
			goto cleanup;
		}
		if (nii_reject_5d(nim, "--calc"))
			goto cleanup;

		nvox_t k_nvox3d = 0;
		if (nii_nvox3d(nim, &k_nvox3d)) {
			printfx("--calc: '%s' exceeds supported size or has invalid dimensions\n", fn);
			goto cleanup;
		}
		nvox_t k_nt = (nvox_t)(nim->nvox / k_nvox3d);

		if (k == 0) {
			nx = nim->nx;
			ny = nim->ny;
			nz = nim->nz;
			nvox3d = k_nvox3d;
			nt0 = k_nt;
			max_nt = k_nt;
			if (k_nt > 1) {
				first_4d_dt = nim->dt;
				first_4d_time_units = nim->time_units;
			}
		} else {
			if (nim->nx != nx || nim->ny != ny || nim->nz != nz) {
				printfx("--calc: dimension mismatch between '%s' (%lldx%lldx%lld) and '%s' (%lldx%lldx%lld)\n",
				        in_files[0], (long long)nx, (long long)ny, (long long)nz,
				        fn, (long long)nim->nx, (long long)nim->ny, (long long)nim->nz);
				goto cleanup;
			}
			if (k_nt != 1) {
				if (max_nt == 1) {
					max_nt = k_nt;
					first_4d_dt = nim->dt;
					first_4d_time_units = nim->time_units;
				} else if (k_nt != max_nt) {
					printfx("--calc: incompatible volume count between '%s' (%lld) and '%s' (%lld)\n",
					        in_files[0], (long long)max_nt, fn, (long long)k_nt);
					goto cleanup;
				}
			}
			if (check_dims && calc_check_same_grid(in_nims[0], nim, in_files[0], fn))
				goto cleanup;
		}

		calc_init_input_view(&views[k], nim, nvox3d, k_nt);
	}

	/* Resolve output datatype against input[0]'s header. */
	in_hdr ihdr0 = set_input_hdr(in_nims[0]);
	int default_dtOut = (dtCalc == DT_FLOAT64) ? DT_FLOAT64 : DT_FLOAT32;
	if (!odt_specified) {
		dtOut = default_dtOut;
	} else if (odtIsInput) {
		if (!odtInputForce && ihdr0.scl_slope != 0.0f &&
		    (ihdr0.scl_slope != 1.0f || ihdr0.scl_inter != 0.0f)) {
			if (!quiet) {
				printfx("ignoring '-odt input' because input image uses scaling (slope = %g, intercept = %g); use '-odt input_force' to override this behavior\n",
				        ihdr0.scl_slope, ihdr0.scl_inter);
			}
			dtOut = default_dtOut;
		} else {
			dtOut = ihdr0.datatype;
		}
	}
	if (odtScaled && dtOut != DT_UINT8 && dtOut != DT_INT16 &&
	    dtOut != DT_UINT16 && dtOut != DT_INT32) {
		printfx("--calc: '+' (range-preserving scaling) applies to integer datatypes only: char+ short+ ushort+ int+\n");
		goto cleanup;
	}
	if (!calc_is_supported_out_dt(dtOut)) {
		printfx("--calc: unsupported output datatype %d (use -odt char|short|ushort|int|float|double)\n", dtOut);
		goto cleanup;
	}

	int work_dt = (dtCalc == DT_FLOAT64 || dtOut == DT_FLOAT64) ? DT_FLOAT64 : DT_FLOAT32;
	size_t elem_size = (work_dt == DT_FLOAT64) ? sizeof(double) : sizeof(float);

	if (nvox3d > NVOX_MAX / max_nt) {
		printfx("--calc: output image exceeds supported voxel count\n");
		goto cleanup;
	}
	nvox_t nvox_out = nvox3d * max_nt;
	size_t out_bytes = 0;
	if (nii_mul_size((size_t)nvox_out, elem_size, &out_bytes)) {
		printfx("--calc: output allocation size overflow\n");
		goto cleanup;
	}

	if (!use_outfiles) {
		primary_data = malloc(out_bytes);
		if (!primary_data) {
			printfx("--calc: out of memory allocating output image\n");
			goto cleanup;
		}
	} else {
		extra_datas = (void **)calloc(out_syms.count, sizeof(void *));
		if (!extra_datas) {
			printfx("--calc: out of memory\n");
			goto cleanup;
		}
		n_extra_alloc = out_syms.count;
		for (size_t m = 0; m < out_syms.count; m++) {
			extra_datas[m] = malloc(out_bytes);
			if (!extra_datas[m]) {
				printfx("--calc: out of memory allocating output '%s'\n", out_paths.items[m]);
				goto cleanup;
			}
		}
	}

	if (verbose) {
		printfx("--calc: %lldx%lldx%lldx%lld, %d input(s), eval_width=%d\n",
		        (long long)nx, (long long)ny, (long long)nz, (long long)max_nt,
		        n_inputs, eval_width);
	}

	/* Evaluate expression across all voxels. */
	if (calc_run_engine(prog, views, n_inputs, nvox3d, max_nt,
	                    work_dt, primary_data,
	                    extra_datas, out_slots, use_outfiles ? out_syms.count : 0,
	                    &opts, eval_width, "--calc") != 0)
		goto cleanup;

	/* Free input payloads before datatype conversion and saving (retaining in_nims[0] as template). */
	for (int k = 1; k < n_loaded; k++) {
		nifti_image_free(in_nims[k]);
		in_nims[k] = NULL;
	}
	free(in_nims[0]->data);
	in_nims[0]->data = NULL;

	/* Prepare output header template from in_nims[0]. */
	nifti_image *tmpl = in_nims[0];
	int do_copy_header = (copy_header >= 0) ? copy_header : (n_inputs == 1 ? 1 : 0);
	tmpl->nx = nx;
	tmpl->ny = ny;
	tmpl->nz = nz;
	tmpl->nt = max_nt;
	tmpl->nu = 1;
	tmpl->nv = 1;
	tmpl->nw = 1;
	tmpl->dim[1] = nx;
	tmpl->dim[2] = ny;
	tmpl->dim[3] = nz;
	tmpl->dim[4] = max_nt;
	tmpl->dim[5] = 1;
	tmpl->dim[6] = 1;
	tmpl->dim[7] = 1;
	tmpl->ndim = (max_nt > 1) ? 4 : 3;
	tmpl->dim[0] = tmpl->ndim;
	tmpl->nvox = (int64_t)nvox_out;
	if (nt0 == 1 && max_nt > 1 && first_4d_dt > 0.0) {
		tmpl->dt = first_4d_dt;
		tmpl->pixdim[4] = first_4d_dt;
		tmpl->time_units = first_4d_time_units;
	}
	tmpl->cal_min = 0.0;
	tmpl->cal_max = 0.0;

	if (!do_copy_header) {
		memset(tmpl->descrip, 0, sizeof(tmpl->descrip));
		memset(tmpl->aux_file, 0, sizeof(tmpl->aux_file));
		memset(tmpl->intent_name, 0, sizeof(tmpl->intent_name));
		tmpl->intent_code = NIFTI_INTENT_NONE;
		tmpl->intent_p1 = 0.0;
		tmpl->intent_p2 = 0.0;
		tmpl->intent_p3 = 0.0;
		tmpl->freq_dim = 0;
		tmpl->phase_dim = 0;
		tmpl->slice_dim = 0;
		tmpl->slice_code = 0;
		tmpl->slice_start = 0;
		tmpl->slice_end = 0;
		tmpl->slice_duration = 0.0;
		tmpl->toffset = 0.0;
		if (tmpl->ext_list) {
			for (int ei = 0; ei < tmpl->num_ext; ei++)
				free(tmpl->ext_list[ei].edata);
			free(tmpl->ext_list);
			tmpl->ext_list = NULL;
			tmpl->num_ext = 0;
		}
	}

	/* Save output(s) and propagate every write status. */
	int save_rc = 0;
	if (!use_outfiles) {
		save_rc = calc_save_one_output(tmpl, &primary_data, work_dt, dtOut, odtScaled,
		                               &ihdr0, primary_out, gzMode);
	} else {
		for (size_t m = 0; m < out_paths.count; m++) {
			if (calc_save_one_output(tmpl, &extra_datas[m], work_dt, dtOut, odtScaled,
			                         &ihdr0, out_paths.items[m], gzMode) != 0)
				save_rc = 1;
		}
	}

	if (save_rc == 0)
		rc = EXIT_SUCCESS;

cleanup:
	if (extra_datas) {
		for (size_t m = 0; m < n_extra_alloc; m++)
			free(extra_datas[m]);
		free(extra_datas);
	}
	free(primary_data);
	if (pref_ref)
		nifti_image_free(pref_ref);
	if (in_nims) {
		for (int k = 0; k < n_loaded; k++) {
			if (in_nims[k])
				nifti_image_free(in_nims[k]);
		}
		free(in_nims);
	}
	free(views);
	free(out_slots);
	calc_program_free(prog);
	free(expfile_expr);
	calc_strvec_free(&out_paths, 0);
	calc_strvec_free(&out_syms, 0);
	calc_strvec_free(&filelist_entries, 1);
	calc_strvec_free(&pos_args, 0);
	return rc;
}

#else
typedef int niimath_calc_unused_t;
#endif /* HAVE_CALC */
