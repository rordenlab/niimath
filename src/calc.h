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

/* calc.h - minccalc-style expression math CLI and NIfTI driver for niimath */

#ifndef NIIMATH_CALC_H
#define NIIMATH_CALC_H

#ifdef __cplusplus
extern "C" {
#endif

#ifdef HAVE_CALC

#include "core.h"
#include "calc_expr.h"

/* Standalone subcommand entry point for:
 *   niimath --calc [options] <in1> [<in2> ...] <out>
 *   niimath --calc [options] -outfile <sym> <path> [...] <in1> [<in2> ...]
 */
int niimath_calc_main(int argc, char *argv[]);

/* Pipeline helpers for:
 *   niimath <in> [ops...] -calc <expr> [-in <file> ...] [opts...] [ops...] <out>
 * Evaluates <expr> with `nim` as A[0] and extra_imgs[0..n_extra-1] as A[1..n_extra],
 * updating `nim` in place (expanding 3D nim to 4D if any extra image is 4D).
 * Returns 0 on success, non-zero on error.
 */
int nifti_calc_f32(nifti_image *nim, const char *expr,
                   nifti_image *const *extra_imgs, int n_extra,
                   const calc_eval_opts_t *opts, int eval_width);

int nifti_calc_f64(nifti_image *nim, const char *expr,
                   nifti_image *const *extra_imgs, int n_extra,
                   const calc_eval_opts_t *opts, int eval_width);

#endif /* HAVE_CALC */

#ifdef __cplusplus
}
#endif

#endif /* NIIMATH_CALC_H */
