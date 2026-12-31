/*
 * calc_expr.h - Clean-room minccalc-style voxel expression engine for niimath
 *
 * Copyright (c) 2026, Chris Rorden's Lab
 * All rights reserved.
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions are met:
 *
 * 1. Redistributions of source code must retain the above copyright notice,
 *    this list of conditions and the following disclaimer.
 *
 * 2. Redistributions in binary form must reproduce the above copyright notice,
 *    this list of conditions and the following disclaimer in the documentation
 *    and/or other materials provided with the distribution.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
 * AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
 * IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
 * ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
 * LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
 * CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
 * SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
 * INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
 * CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
 * ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
 * POSSIBILITY OF SUCH DAMAGE.
 *
 * NOTE: calc_expr.c MUST be compiled with strict IEEE-754 floating point
 * (-fno-fast-math -ffp-contract=off; MSVC /fp:precise).
 */

#ifndef NIIMATH_CALC_EXPR_H
#define NIIMATH_CALC_EXPR_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#define CALC_DEFAULT_EVAL_WIDTH 256
#define CALC_MAX_EVAL_WIDTH     65536
#define CALC_MAX_PARSE_DEPTH    128
#define CALC_ERR_BUF_SIZE       512

typedef enum {
    CALC_OK = 0,
    CALC_ERR_SYNTAX = 1,
    CALC_ERR_TYPE = 2,
    CALC_ERR_RUNTIME = 3,
    CALC_ERR_BOUNDS = 4,
    CALC_ERR_NOMEM = 5,
    CALC_ERR_ARG = 6
} calc_status_t;

typedef struct {
    int propagate_nan;     /* 1 = -propagate_nan (default), 0 = -ignore_nan */
    double illegal_value;  /* default NAN (-nan), 0.0 (-zero), or custom (-illegal_value) */
    int debug;             /* 1 = debug mode */
    uint64_t rand_seed;    /* PRNG seed for rand()/randn() (default 1ULL) */
} calc_eval_opts_t;

typedef struct calc_program calc_program_t;
typedef struct calc_ctx calc_ctx_t;

typedef struct {
    int sym_slot;          /* from calc_program_find_output_symbol() */
    double *dst;           /* length >= width; receives chunk output */
} calc_out_binding_t;

void calc_eval_opts_init(calc_eval_opts_t *opts);
double calc_expr_nan(void);
int calc_expr_isnan(double x);
int calc_expr_isfinite(double x);

/* Strips lines whose first non-whitespace char is '#' (minccalc -expfile rule).
 * Inline '#' is NOT stripped. Returns malloc'd NUL-terminated string, or NULL on OOM. */
char *calc_preprocess_expfile(const char *src);

/* Compiles expression string into an immutable, thread-shareable program.
 * n_inputs: len(A) (>= 1).
 * require_scalar_result: non-zero rejects vector top-level expressions.
 * Returns NULL on error and populates errbuf (if non-NULL and errbuf_len > 0). */
calc_program_t *calc_compile(const char *expr, int n_inputs,
                             int require_scalar_result,
                             char *errbuf, size_t errbuf_len);
void calc_program_free(calc_program_t *prog);

/* Returns malloc'd human-readable AST dump (caller frees), or NULL on OOM. */
char *calc_program_dump(const calc_program_t *prog);

/* Lookup scalar symbol slot for -outfile:
 * >= 0: valid assigned scalar symbol slot
 * -1: symbol not found
 * -2: vector symbol (starts with A-Z)
 * -3: scalar symbol exists but is never assigned */
int calc_program_find_output_symbol(const calc_program_t *prog, const char *name);
int calc_program_is_scalar(const calc_program_t *prog);

/* Reusable per-thread evaluation context (one per OpenMP thread). */
calc_ctx_t *calc_ctx_create(const calc_program_t *prog, size_t max_width,
                            const calc_eval_opts_t *opts);
void calc_ctx_free(calc_ctx_t *ctx);

/* Set starting global voxel index for the next calc_eval_chunk() call so
 * counter-based rand()/randn() are invariant to eval_width and OpenMP threads. */
void calc_ctx_set_voxel_offset(calc_ctx_t *ctx, uint64_t voxel_offset);

/* Evaluate one chunk of `width` voxels (1 <= width <= max_width).
 * inputs[0..n_inputs-1]: each points to `width` doubles.
 * primary_out: if non-NULL, receives top-level scalar result (must be NULL if vector).
 * extra_outs[0..n_extra_outs-1]: named scalar symbol outputs copied after eval. */
calc_status_t calc_eval_chunk(calc_ctx_t *ctx,
                              size_t width,
                              const double *const *inputs,
                              double *primary_out,
                              const calc_out_binding_t *extra_outs,
                              size_t n_extra_outs,
                              char *errbuf, size_t errbuf_len);

#ifdef __cplusplus
}
#endif

#endif /* NIIMATH_CALC_EXPR_H */
