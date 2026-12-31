/*
 * calc_expr.c - Clean-room minccalc-style voxel expression engine for niimath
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
 * MUST be compiled with strict IEEE-754 floating point:
 *   GCC/Clang/Emscripten: -fno-fast-math -ffp-contract=off
 *   MSVC:                 /fp:precise
 */

#include "calc_expr.h"

#include <limits.h>
#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Bounded maximum vector length produced by a range or vector literal. */
#define CALC_MAX_VEC_LEN 1048576U

/* Range endpoint inclusion flags. */
#define CALC_RANGE_EXACT_LOWER 1
#define CALC_RANGE_EXACT_UPPER 2

/* =========================================================================
 * Strict IEEE-754 helpers & portability utilities
 * ========================================================================= */

double calc_expr_nan(void) {
#ifdef NAN
    return (double)NAN;
#else
    volatile double z = 0.0;
    return z / z;
#endif
}

int calc_expr_isnan(double x) {
    return isnan(x) ? 1 : 0;
}

int calc_expr_isfinite(double x) {
    return isfinite(x) ? 1 : 0;
}

static int calc_expr_isinf(double x) {
    return isinf(x) ? 1 : 0;
}

void calc_eval_opts_init(calc_eval_opts_t *opts) {
    if (!opts) return;
    opts->propagate_nan = 1;
    opts->illegal_value = calc_expr_nan();
    opts->debug = 0;
    opts->rand_seed = 1ULL;
}

static int calc_mul_size(size_t a, size_t b, size_t *out) {
    if (a != 0 && b > ((size_t)-1) / a) return 0;
    *out = a * b;
    return 1;
}

static int calc_is_lower_ascii(unsigned char c) {
    return (c >= 'a' && c <= 'z');
}

static int calc_is_upper_ascii(unsigned char c) {
    return (c >= 'A' && c <= 'Z');
}

static int calc_is_alpha_ascii(unsigned char c) {
    return calc_is_lower_ascii(c) || calc_is_upper_ascii(c);
}

static int calc_is_digit_ascii(unsigned char c) {
    return (c >= '0' && c <= '9');
}

static int calc_is_ident_cont_ascii(unsigned char c) {
    return calc_is_alpha_ascii(c) || calc_is_digit_ascii(c) || c == '_';
}

static char *calc_strndup_safe(const char *s, size_t len) {
    char *out = (char *)malloc(len + 1);
    if (!out) return NULL;
    if (len > 0) memcpy(out, s, len);
    out[len] = '\0';
    return out;
}

static void calc_write_err(char *errbuf, size_t errbuf_len, const char *fmt, ...) {
    va_list ap;
    if (!errbuf || errbuf_len == 0) return;
    va_start(ap, fmt);
    (void)vsnprintf(errbuf, errbuf_len, fmt, ap);
    va_end(ap);
    errbuf[errbuf_len - 1] = '\0';
}

/* =========================================================================
 * -expfile preprocessor
 * ========================================================================= */

char *calc_preprocess_expfile(const char *src) {
    size_t len, i, j, line_start;
    char *out;
    int at_bol, in_comment;

    if (!src) return NULL;
    len = strlen(src);
    out = (char *)malloc(len + 1);
    if (!out) return NULL;

    j = 0;
    line_start = 0;
    at_bol = 1;
    in_comment = 0;

    for (i = 0; i < len; i++) {
        char ch = src[i];
        if (ch == '\n') {
            out[j++] = '\n';
            line_start = j;
            at_bol = 1;
            in_comment = 0;
        } else if (in_comment) {
            /* Discard characters until newline. */
        } else if (at_bol && ch == '#') {
            /* Rewind any leading horizontal whitespace on this comment line. */
            j = line_start;
            in_comment = 1;
            at_bol = 0;
        } else if (ch == ' ' || ch == '\t' || ch == '\f' || ch == '\v' || ch == '\r') {
            out[j++] = ch;
        } else {
            at_bol = 0;
            out[j++] = ch;
        }
    }
    out[j] = '\0';
    return out;
}

/* =========================================================================
 * AST representation
 * ========================================================================= */

typedef enum {
    NODE_REAL = 0,
    NODE_NAN,
    NODE_IDENT,
    NODE_EXPRLIST,
    NODE_ASSIGN,
    NODE_LET,
    NODE_IFELSE,
    NODE_FOR,
    NODE_VEC,
    NODE_RANGE,
    NODE_GEN,
    NODE_INDEX,

    /* Binary scalar arithmetic / compare / boolean */
    NODE_ADD,
    NODE_SUB,
    NODE_MUL,
    NODE_DIV,
    NODE_POW,
    NODE_MOD,
    NODE_REM,
    NODE_THR,
    NODE_UTHR,
    NODE_MAS,
    NODE_ATAN2,
    NODE_LT,
    NODE_LE,
    NODE_GT,
    NODE_GE,
    NODE_EQ,
    NODE_NE,
    NODE_AND,
    NODE_OR,

    /* 0-arg scalar PRNG functions */
    NODE_RAND,
    NODE_RANDN,

    /* Unary scalar ops & math functions */
    NODE_NEG,
    NODE_POS,
    NODE_NOT,
    NODE_ISNAN,
    NODE_ISINF,
    NODE_ISFINITE,
    NODE_NAN_ZERO,
    NODE_NANM,
    NODE_ABS,
    NODE_SQRT,
    NODE_SQR,
    NODE_RECIP,
    NODE_BIN,
    NODE_BINV,
    NODE_EXP,
    NODE_LOG,
    NODE_LOG10,
    NODE_SIN,
    NODE_COS,
    NODE_TAN,
    NODE_ASIN,
    NODE_ACOS,
    NODE_ATAN,
    NODE_SINH,
    NODE_COSH,
    NODE_TANH,
    NODE_FLOOR,
    NODE_CEIL,
    NODE_ROUND,
    NODE_TRUNC,
    NODE_H2C,
    NODE_C2H,
    NODE_ZTOP,
    NODE_ZTOPC,
    NODE_PTOZ,
    NODE_PTOZC,

    /* 3-arg scalar functions */
    NODE_CLAMP,
    NODE_SEGMENT,

    /* Vector reductions */
    NODE_LEN,
    NODE_SUM,
    NODE_PROD,
    NODE_AVG,
    NODE_MAX,
    NODE_MIN,
    NODE_IMAX,
    NODE_IMIN,
    NODE_STD,
    NODE_MEDIAN,
    NODE_PERC
} calc_node_kind_t;

typedef struct calc_node calc_node_t;

typedef struct {
    int sym_slot;
    int sym_is_scalar;
    calc_node_t *expr;
} calc_let_bind_t;

struct calc_node {
    calc_node_kind_t kind;
    int is_scalar;
    int flags;
    int line;
    int col;

    double real_val;

    /* Symbol reference (NODE_IDENT, NODE_ASSIGN, NODE_FOR, NODE_GEN). */
    int sym_slot;
    int sym_is_scalar;

    /* Unique call-site id for NODE_RAND / NODE_RANDN (-1 otherwise). */
    int rand_id;

    /* Fixed children (up to 3). */
    calc_node_t *child[3];
    int n_fixed;

    /* Variable-length children (NODE_EXPRLIST, NODE_VEC). */
    calc_node_t **items;
    size_t n_items;

    /* Bindings for NODE_LET (body is in child[0]). */
    calc_let_bind_t *bindings;
    size_t n_bindings;
};

typedef struct {
    char *name;
    int slot;
    int is_scalar;
    int assigned;
} calc_sym_t;

struct calc_program {
    calc_node_t *root;
    int n_inputs;
    int a_reassigned;

    calc_sym_t *scalar_syms;
    int n_scalar_syms;
    int cap_scalar_syms;

    calc_sym_t *vector_syms;
    int n_vector_syms;
    int cap_vector_syms;

    /* Flat arena list of all allocated AST nodes for O(N) non-recursive free. */
    calc_node_t **all_nodes;
    size_t n_nodes;
    size_t cap_nodes;

    /* Number of NODE_RAND / NODE_RANDN call sites in the AST. */
    int n_rand_nodes;
};

static calc_node_t *prog_new_node(calc_program_t *prog, calc_node_kind_t kind,
                                  int is_scalar, int line, int col) {
    calc_node_t *n = NULL;
    if ((kind == NODE_RAND || kind == NODE_RANDN) && prog->n_rand_nodes == INT_MAX) {
        return NULL;
    }
    if (prog->n_nodes == prog->cap_nodes) {
        size_t new_cap = (prog->cap_nodes == 0) ? 64 : prog->cap_nodes * 2;
        size_t bytes = 0;
        calc_node_t **tmp = NULL;
        if (!calc_mul_size(new_cap, sizeof(*tmp), &bytes)) return NULL;
        tmp = (calc_node_t **)realloc(prog->all_nodes, bytes);
        if (!tmp) return NULL;
        prog->all_nodes = tmp;
        prog->cap_nodes = new_cap;
    }
    n = (calc_node_t *)calloc(1, sizeof(*n));
    if (!n) return NULL;
    n->kind = kind;
    n->is_scalar = is_scalar;
    n->line = line;
    n->col = col;
    n->sym_slot = -1;
    n->rand_id = (kind == NODE_RAND || kind == NODE_RANDN) ? prog->n_rand_nodes++ : -1;
    prog->all_nodes[prog->n_nodes++] = n;
    return n;
}

static calc_sym_t *prog_find_sym(calc_program_t *prog, const char *name,
                                 size_t len, int is_scalar) {
    calc_sym_t *arr = is_scalar ? prog->scalar_syms : prog->vector_syms;
    int n = is_scalar ? prog->n_scalar_syms : prog->n_vector_syms;
    int i;
    for (i = 0; i < n; i++) {
        if (strlen(arr[i].name) == len && memcmp(arr[i].name, name, len) == 0) {
            return &arr[i];
        }
    }
    return NULL;
}

static calc_sym_t *prog_intern_sym(calc_program_t *prog, const char *name,
                                   size_t len, int is_scalar) {
    calc_sym_t *existing = prog_find_sym(prog, name, len, is_scalar);
    calc_sym_t **arr_ptr;
    int *n_ptr;
    int *cap_ptr;
    char *copy = NULL;
    calc_sym_t *slot_ptr;

    if (existing) return existing;

    arr_ptr = is_scalar ? &prog->scalar_syms : &prog->vector_syms;
    n_ptr = is_scalar ? &prog->n_scalar_syms : &prog->n_vector_syms;
    cap_ptr = is_scalar ? &prog->cap_scalar_syms : &prog->cap_vector_syms;

    if (*n_ptr == *cap_ptr) {
        int new_cap = (*cap_ptr == 0) ? 16 : (*cap_ptr * 2);
        size_t bytes = 0;
        calc_sym_t *tmp = NULL;
        if (new_cap < *cap_ptr) return NULL;
        if (!calc_mul_size((size_t)new_cap, sizeof(*tmp), &bytes)) return NULL;
        tmp = (calc_sym_t *)realloc(*arr_ptr, bytes);
        if (!tmp) return NULL;
        *arr_ptr = tmp;
        *cap_ptr = new_cap;
    }

    copy = calc_strndup_safe(name, len);
    if (!copy) return NULL;

    slot_ptr = &(*arr_ptr)[*n_ptr];
    slot_ptr->name = copy;
    slot_ptr->slot = *n_ptr;
    slot_ptr->is_scalar = is_scalar;
    slot_ptr->assigned = 0;
    (*n_ptr)++;
    return slot_ptr;
}

void calc_program_free(calc_program_t *prog) {
    size_t i;
    int j;
    if (!prog) return;
    for (i = 0; i < prog->n_nodes; i++) {
        calc_node_t *n = prog->all_nodes[i];
        if (n) {
            free(n->items);
            free(n->bindings);
            free(n);
        }
    }
    free(prog->all_nodes);
    for (j = 0; j < prog->n_scalar_syms; j++) {
        free(prog->scalar_syms[j].name);
    }
    free(prog->scalar_syms);
    for (j = 0; j < prog->n_vector_syms; j++) {
        free(prog->vector_syms[j].name);
    }
    free(prog->vector_syms);
    free(prog);
}

int calc_program_find_output_symbol(const calc_program_t *prog, const char *name) {
    int i;
    if (!prog || !name || name[0] == '\0') return -1;
    if (calc_is_upper_ascii((unsigned char)name[0])) return -2;
    for (i = 0; i < prog->n_scalar_syms; i++) {
        if (strcmp(prog->scalar_syms[i].name, name) == 0) {
            return prog->scalar_syms[i].assigned ? prog->scalar_syms[i].slot : -3;
        }
    }
    return -1;
}

int calc_program_is_scalar(const calc_program_t *prog) {
    if (!prog || !prog->root) return 0;
    return prog->root->is_scalar ? 1 : 0;
}

/* =========================================================================
 * Reentrant Lexer (with 2-token lookahead support in parser)
 * ========================================================================= */

typedef enum {
    TOK_EOF = 0,
    TOK_ERR,
    TOK_REAL,
    TOK_NAN,
    TOK_IDENT,

    /* Control / language keywords */
    TOK_LET,
    TOK_IN,
    TOK_TO,
    TOK_IF,
    TOK_ELSE,
    TOK_FOR,

    /* 1-arg scalar math keywords */
    TOK_ISNAN,
    TOK_SQRT,
    TOK_ABS,
    TOK_EXP,
    TOK_LOG,
    TOK_SIN,
    TOK_COS,
    TOK_TAN,
    TOK_ASIN,
    TOK_ACOS,
    TOK_ATAN,

    /* 3-arg scalar function keywords */
    TOK_CLAMP,
    TOK_SEGMENT,

    /* 1-arg vector reduction keywords */
    TOK_AVG,
    TOK_SUM,
    TOK_PROD,
    TOK_LEN,
    TOK_MAX,
    TOK_MIN,
    TOK_IMAX,
    TOK_IMIN,

    /* Operators & punctuation */
    TOK_LE,
    TOK_GE,
    TOK_EQ,
    TOK_NE,
    TOK_AND,
    TOK_OR,
    TOK_LT,
    TOK_GT,
    TOK_NOT,
    TOK_PLUS,
    TOK_MINUS,
    TOK_STAR,
    TOK_SLASH,
    TOK_CARET,
    TOK_ASSIGN,
    TOK_LPAREN,
    TOK_RPAREN,
    TOK_LBRACK,
    TOK_RBRACK,
    TOK_LBRACE,
    TOK_RBRACE,
    TOK_COMMA,
    TOK_PIPE,
    TOK_SEMI,
    TOK_COLON,
    TOK_QMARK
} calc_tok_kind_t;

typedef struct {
    calc_tok_kind_t kind;
    const char *start;
    size_t len;
    double real_val;
    int line;
    int col;
} calc_tok_t;

typedef struct {
    const char *src;
    size_t pos;
    int line;
    int col;
    char err[128];
} calc_lexer_t;

typedef struct {
    const char *text;
    size_t len;
    calc_tok_kind_t kind;
} calc_kw_entry_t;

static const calc_kw_entry_t kKeywords[] = {
    { "NaN",     3, TOK_NAN },
    { "abs",     3, TOK_ABS },
    { "acos",    4, TOK_ACOS },
    { "asin",    4, TOK_ASIN },
    { "atan",    4, TOK_ATAN },
    { "avg",     3, TOK_AVG },
    { "clamp",   5, TOK_CLAMP },
    { "cos",     3, TOK_COS },
    { "else",    4, TOK_ELSE },
    { "exp",     3, TOK_EXP },
    { "for",     3, TOK_FOR },
    { "if",      2, TOK_IF },
    { "imax",    4, TOK_IMAX },
    { "imin",    4, TOK_IMIN },
    { "in",      2, TOK_IN },
    { "isnan",   5, TOK_ISNAN },
    { "len",     3, TOK_LEN },
    { "let",     3, TOK_LET },
    { "log",     3, TOK_LOG },
    { "max",     3, TOK_MAX },
    { "min",     3, TOK_MIN },
    { "prod",    4, TOK_PROD },
    { "segment", 7, TOK_SEGMENT },
    { "sin",     3, TOK_SIN },
    { "sqrt",    4, TOK_SQRT },
    { "sum",     3, TOK_SUM },
    { "tan",     3, TOK_TAN },
    { "to",      2, TOK_TO }
};

static calc_tok_kind_t lookup_keyword(const char *s, size_t len) {
    size_t lo = 0;
    size_t hi = sizeof(kKeywords) / sizeof(kKeywords[0]);
    while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2;
        size_t mlen = kKeywords[mid].len;
        size_t cmp_len = (len < mlen) ? len : mlen;
        int c = memcmp(s, kKeywords[mid].text, cmp_len);
        if (c == 0) {
            if (len == mlen) return kKeywords[mid].kind;
            c = (len < mlen) ? -1 : 1;
        }
        if (c < 0) hi = mid;
        else lo = mid + 1;
    }
    return TOK_IDENT;
}

static void lexer_init(calc_lexer_t *lex, const char *src) {
    lex->src = src;
    lex->pos = 0;
    lex->line = 1;
    lex->col = 1;
    lex->err[0] = '\0';
}

static calc_tok_t lexer_next(calc_lexer_t *lex) {
    calc_tok_t tok;
    const char *s = lex->src;
    unsigned char ch;

    memset(&tok, 0, sizeof(tok));

    /* Skip whitespace: space, tab, CR, LF, FF, VT. */
    for (;;) {
        ch = (unsigned char)s[lex->pos];
        if (ch == ' ' || ch == '\t' || ch == '\r' || ch == '\f' || ch == '\v') {
            lex->pos++;
            lex->col++;
        } else if (ch == '\n') {
            lex->pos++;
            lex->line++;
            lex->col = 1;
        } else {
            break;
        }
    }

    tok.start = s + lex->pos;
    tok.line = lex->line;
    tok.col = lex->col;

    if (ch == '\0') {
        tok.kind = TOK_EOF;
        tok.len = 0;
        return tok;
    }

    /* Identifier or keyword: [a-zA-Z][_a-zA-Z0-9]* */
    if (calc_is_alpha_ascii(ch)) {
        size_t start_pos = lex->pos;
        lex->pos++;
        lex->col++;
        while (calc_is_ident_cont_ascii((unsigned char)s[lex->pos])) {
            lex->pos++;
            lex->col++;
        }
        tok.len = lex->pos - start_pos;
        tok.kind = lookup_keyword(tok.start, tok.len);
        return tok;
    }

    /* Numeric literal:
     *   [0-9]+(\.[0-9]*)?([eE][-+]?[0-9]+)?
     *   \.[0-9]+([eE][-+]?[0-9]+)?
     */
    if (calc_is_digit_ascii(ch) ||
        (ch == '.' && calc_is_digit_ascii((unsigned char)s[lex->pos + 1]))) {
        size_t start_pos = lex->pos;
        char num_buf[128];
        char *heap_buf = NULL;
        char *parse_buf = num_buf;
        char *endptr = NULL;

        if (ch == '.') {
            lex->pos++;
            lex->col++;
            while (calc_is_digit_ascii((unsigned char)s[lex->pos])) {
                lex->pos++;
                lex->col++;
            }
        } else {
            while (calc_is_digit_ascii((unsigned char)s[lex->pos])) {
                lex->pos++;
                lex->col++;
            }
            if (s[lex->pos] == '.') {
                lex->pos++;
                lex->col++;
                while (calc_is_digit_ascii((unsigned char)s[lex->pos])) {
                    lex->pos++;
                    lex->col++;
                }
            }
        }

        /* Optional exponent: [eE][-+]?[0-9]+ */
        if (s[lex->pos] == 'e' || s[lex->pos] == 'E') {
            size_t ep = lex->pos + 1;
            if (s[ep] == '+' || s[ep] == '-') ep++;
            if (calc_is_digit_ascii((unsigned char)s[ep])) {
                while (calc_is_digit_ascii((unsigned char)s[ep])) ep++;
                lex->col += (int)(ep - lex->pos);
                lex->pos = ep;
            }
        }

        tok.len = lex->pos - start_pos;
        if (tok.len >= sizeof(num_buf)) {
            heap_buf = calc_strndup_safe(tok.start, tok.len);
            if (!heap_buf) {
                tok.kind = TOK_ERR;
                calc_write_err(lex->err, sizeof(lex->err), "out of memory parsing number");
                return tok;
            }
            parse_buf = heap_buf;
        } else {
            memcpy(num_buf, tok.start, tok.len);
            num_buf[tok.len] = '\0';
        }

        tok.real_val = strtod(parse_buf, &endptr);
        if (endptr != parse_buf + tok.len) {
            free(heap_buf);
            tok.kind = TOK_ERR;
            calc_write_err(lex->err, sizeof(lex->err), "invalid numeric literal");
            return tok;
        }
        free(heap_buf);
        tok.kind = TOK_REAL;
        return tok;
    }

    /* Two-character operators */
    if (ch == '<' && s[lex->pos + 1] == '=') {
        tok.kind = TOK_LE; tok.len = 2; lex->pos += 2; lex->col += 2; return tok;
    }
    if (ch == '>' && s[lex->pos + 1] == '=') {
        tok.kind = TOK_GE; tok.len = 2; lex->pos += 2; lex->col += 2; return tok;
    }
    if (ch == '=' && s[lex->pos + 1] == '=') {
        tok.kind = TOK_EQ; tok.len = 2; lex->pos += 2; lex->col += 2; return tok;
    }
    if (ch == '!' && s[lex->pos + 1] == '=') {
        tok.kind = TOK_NE; tok.len = 2; lex->pos += 2; lex->col += 2; return tok;
    }
    if (ch == '&' && s[lex->pos + 1] == '&') {
        tok.kind = TOK_AND; tok.len = 2; lex->pos += 2; lex->col += 2; return tok;
    }
    if (ch == '|' && s[lex->pos + 1] == '|') {
        tok.kind = TOK_OR; tok.len = 2; lex->pos += 2; lex->col += 2; return tok;
    }

    /* Single-character operators and punctuation */
    tok.len = 1;
    lex->pos++;
    lex->col++;
    switch (ch) {
        case '<': tok.kind = TOK_LT;     return tok;
        case '>': tok.kind = TOK_GT;     return tok;
        case '!': tok.kind = TOK_NOT;    return tok;
        case '+': tok.kind = TOK_PLUS;   return tok;
        case '-': tok.kind = TOK_MINUS;  return tok;
        case '*': tok.kind = TOK_STAR;   return tok;
        case '/': tok.kind = TOK_SLASH;  return tok;
        case '^': tok.kind = TOK_CARET;  return tok;
        case '=': tok.kind = TOK_ASSIGN; return tok;
        case '(': tok.kind = TOK_LPAREN; return tok;
        case ')': tok.kind = TOK_RPAREN; return tok;
        case '[': tok.kind = TOK_LBRACK; return tok;
        case ']': tok.kind = TOK_RBRACK; return tok;
        case '{': tok.kind = TOK_LBRACE; return tok;
        case '}': tok.kind = TOK_RBRACE; return tok;
        case ',': tok.kind = TOK_COMMA;  return tok;
        case '|': tok.kind = TOK_PIPE;   return tok;
        case ';': tok.kind = TOK_SEMI;   return tok;
        case ':': tok.kind = TOK_COLON;  return tok;
        case '?': tok.kind = TOK_QMARK;  return tok;
        default:
            tok.kind = TOK_ERR;
            if (ch >= 32 && ch < 127) {
                calc_write_err(lex->err, sizeof(lex->err),
                               "unexpected character '%c'", (char)ch);
            } else {
                calc_write_err(lex->err, sizeof(lex->err),
                               "unexpected byte 0x%02x", (unsigned int)ch);
            }
            return tok;
    }
}

/* =========================================================================
 * Recursive-Descent Parser (exact 13-level minccalc precedence)
 * ========================================================================= */

typedef struct {
    calc_lexer_t lex;
    calc_tok_t cur;
    calc_tok_t next;
    int has_next;

    calc_program_t *prog;
    int depth;
    calc_status_t status;
    char *errbuf;
    size_t errbuf_len;
} calc_parser_t;

static void parser_error(calc_parser_t *p, calc_status_t st, int line, int col,
                         const char *fmt, ...) {
    va_list ap;
    char msg[384];
    if (p->status != CALC_OK) return; /* Preserve first error. */
    p->status = st;
    if (!p->errbuf || p->errbuf_len == 0) return;
    va_start(ap, fmt);
    (void)vsnprintf(msg, sizeof(msg), fmt, ap);
    va_end(ap);
    msg[sizeof(msg) - 1] = '\0';
    if (line > 0) {
        calc_write_err(p->errbuf, p->errbuf_len, "line %d, col %d: %s",
                       line, col, msg);
    } else {
        calc_write_err(p->errbuf, p->errbuf_len, "%s", msg);
    }
}

static void parser_oom(calc_parser_t *p) {
    parser_error(p, CALC_ERR_NOMEM, 0, 0, "out of memory compiling expression");
}

static void parser_advance(calc_parser_t *p) {
    if (p->has_next) {
        p->cur = p->next;
        p->has_next = 0;
    } else {
        p->cur = lexer_next(&p->lex);
    }
    if (p->cur.kind == TOK_ERR) {
        parser_error(p, CALC_ERR_SYNTAX, p->cur.line, p->cur.col, "%s", p->lex.err);
    }
}

static calc_tok_t parser_peek2(calc_parser_t *p) {
    if (!p->has_next) {
        p->next = lexer_next(&p->lex);
        p->has_next = 1;
    }
    return p->next;
}

static int parser_expect(calc_parser_t *p, calc_tok_kind_t kind, const char *what) {
    if (p->status != CALC_OK) return 0;
    if (p->cur.kind != kind) {
        if (p->cur.kind == TOK_EOF) {
            parser_error(p, CALC_ERR_SYNTAX, p->cur.line, p->cur.col,
                         "expected %s before end of expression", what);
        } else {
            parser_error(p, CALC_ERR_SYNTAX, p->cur.line, p->cur.col,
                         "expected %s, got '%.*s'", what,
                         (int)p->cur.len, p->cur.start);
        }
        return 0;
    }
    parser_advance(p);
    return 1;
}

static int parser_enter(calc_parser_t *p, int line, int col) {
    if (p->status != CALC_OK) return 0;
    p->depth++;
    if (p->depth > CALC_MAX_PARSE_DEPTH) {
        parser_error(p, CALC_ERR_SYNTAX, line, col,
                     "maximum expression nesting depth (%d) exceeded",
                     CALC_MAX_PARSE_DEPTH);
        return 0;
    }
    return 1;
}

static void parser_leave(calc_parser_t *p) {
    if (p->depth > 0) p->depth--;
}

static calc_node_t *parse_exprlist(calc_parser_t *p, calc_tok_kind_t stop_tok);
static calc_node_t *parse_expr(calc_parser_t *p);
static calc_node_t *parse_ternary(calc_parser_t *p);
static calc_node_t *parse_or(calc_parser_t *p);
static calc_node_t *parse_and(calc_parser_t *p);
static calc_node_t *parse_eq(calc_parser_t *p);
static calc_node_t *parse_rel(calc_parser_t *p);
static calc_node_t *parse_add(calc_parser_t *p);
static calc_node_t *parse_mul(calc_parser_t *p);
static calc_node_t *parse_unary(calc_parser_t *p);
static calc_node_t *parse_pow(calc_parser_t *p);
static calc_node_t *parse_prefix(calc_parser_t *p);
static calc_node_t *parse_postfix(calc_parser_t *p);
static calc_node_t *parse_primary(calc_parser_t *p);

static calc_node_t *make_binary_scalar(calc_parser_t *p, calc_node_kind_t kind,
                                       calc_node_t *lhs, calc_node_t *rhs,
                                       int line, int col, const char *opname) {
    calc_node_t *n;
    if (p->status != CALC_OK || !lhs || !rhs) return NULL;
    if (!lhs->is_scalar || !rhs->is_scalar) {
        parser_error(p, CALC_ERR_TYPE, line, col,
                     "operator '%s' requires scalar operands", opname);
        return NULL;
    }
    n = prog_new_node(p->prog, kind, 1, line, col);
    if (!n) { parser_oom(p); return NULL; }
    n->child[0] = lhs;
    n->child[1] = rhs;
    n->n_fixed = 2;
    return n;
}

static calc_node_t *make_unary_scalar(calc_parser_t *p, calc_node_kind_t kind,
                                      calc_node_t *arg, int line, int col,
                                      const char *opname) {
    calc_node_t *n;
    if (p->status != CALC_OK || !arg) return NULL;
    if (!arg->is_scalar) {
        parser_error(p, CALC_ERR_TYPE, line, col,
                     "'%s' requires a scalar operand", opname);
        return NULL;
    }
    n = prog_new_node(p->prog, kind, 1, line, col);
    if (!n) { parser_oom(p); return NULL; }
    n->child[0] = arg;
    n->n_fixed = 1;
    return n;
}

static calc_node_t *make_unary_vector_reduction(calc_parser_t *p,
                                                calc_node_kind_t kind,
                                                calc_node_t *arg,
                                                int line, int col,
                                                const char *opname) {
    calc_node_t *n;
    if (p->status != CALC_OK || !arg) return NULL;
    if (arg->is_scalar) {
        parser_error(p, CALC_ERR_TYPE, line, col,
                     "'%s' requires a vector operand", opname);
        return NULL;
    }
    n = prog_new_node(p->prog, kind, 1, line, col);
    if (!n) { parser_oom(p); return NULL; }
    n->child[0] = arg;
    n->n_fixed = 1;
    return n;
}

/* Contextual paren-only extensions (NOT reserved keywords). */
typedef enum {
    EXT_SCALAR = 0,     /* 0, 1, or 2 scalar arguments */
    EXT_VEC_OR_MULTI,   /* 1 vector arg OR 2+ scalar args (std, median) */
    EXT_VEC_SCALAR      /* 1 vector arg + 1 scalar arg (perc) */
} calc_ext_sig_t;

typedef struct {
    const char *name;
    size_t len;
    calc_node_kind_t kind;
    int arity;
    calc_ext_sig_t sig;
} calc_ext_fn_t;

static const calc_ext_fn_t kExtFuncs[] = {
    { "atan2",    5, NODE_ATAN2,    2, EXT_SCALAR },
    { "bin",      3, NODE_BIN,      1, EXT_SCALAR },
    { "binv",     4, NODE_BINV,     1, EXT_SCALAR },
    { "c2h",      3, NODE_C2H,      1, EXT_SCALAR },
    { "ceil",     4, NODE_CEIL,     1, EXT_SCALAR },
    { "cosh",     4, NODE_COSH,     1, EXT_SCALAR },
    { "floor",    5, NODE_FLOOR,    1, EXT_SCALAR },
    { "h2c",      3, NODE_H2C,      1, EXT_SCALAR },
    { "isfinite", 8, NODE_ISFINITE, 1, EXT_SCALAR },
    { "isinf",    5, NODE_ISINF,    1, EXT_SCALAR },
    { "log10",    5, NODE_LOG10,    1, EXT_SCALAR },
    { "mas",      3, NODE_MAS,      2, EXT_SCALAR },
    { "median",   6, NODE_MEDIAN,   1, EXT_VEC_OR_MULTI },
    { "mod",      3, NODE_MOD,      2, EXT_SCALAR },
    { "nan",      3, NODE_NAN_ZERO, 1, EXT_SCALAR },
    { "nanm",     4, NODE_NANM,     1, EXT_SCALAR },
    { "perc",     4, NODE_PERC,     2, EXT_VEC_SCALAR },
    { "pow",      3, NODE_POW,      2, EXT_SCALAR },
    { "ptoz",     4, NODE_PTOZ,     1, EXT_SCALAR },
    { "ptozc",    5, NODE_PTOZC,    1, EXT_SCALAR },
    { "rand",     4, NODE_RAND,     0, EXT_SCALAR },
    { "randn",    5, NODE_RANDN,    0, EXT_SCALAR },
    { "recip",    5, NODE_RECIP,    1, EXT_SCALAR },
    { "rem",      3, NODE_REM,      2, EXT_SCALAR },
    { "round",    5, NODE_ROUND,    1, EXT_SCALAR },
    { "sinh",     4, NODE_SINH,     1, EXT_SCALAR },
    { "sqr",      3, NODE_SQR,      1, EXT_SCALAR },
    { "std",      3, NODE_STD,      1, EXT_VEC_OR_MULTI },
    { "tanh",     4, NODE_TANH,     1, EXT_SCALAR },
    { "thr",      3, NODE_THR,      2, EXT_SCALAR },
    { "trunc",    5, NODE_TRUNC,    1, EXT_SCALAR },
    { "uthr",     4, NODE_UTHR,     2, EXT_SCALAR },
    { "ztop",     4, NODE_ZTOP,     1, EXT_SCALAR },
    { "ztopc",    5, NODE_ZTOPC,    1, EXT_SCALAR }
};

static const calc_ext_fn_t *lookup_ext_func(const char *s, size_t len) {
    size_t lo = 0;
    size_t hi = sizeof(kExtFuncs) / sizeof(kExtFuncs[0]);
    while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2;
        size_t mlen = kExtFuncs[mid].len;
        size_t cmp_len = (len < mlen) ? len : mlen;
        int c = memcmp(s, kExtFuncs[mid].name, cmp_len);
        if (c == 0) {
            if (len == mlen) return &kExtFuncs[mid];
            c = (len < mlen) ? -1 : 1;
        }
        if (c < 0) hi = mid;
        else lo = mid + 1;
    }
    return NULL;
}

/* exprlist := expr ( ';' expr )* [ ';' ] */
static calc_node_t *parse_exprlist(calc_parser_t *p, calc_tok_kind_t stop_tok) {
    calc_node_t **items = NULL;
    size_t count = 0;
    size_t cap = 0;
    calc_node_t *first = NULL;
    calc_node_t *node = NULL;
    int start_line = p->cur.line;
    int start_col = p->cur.col;

    if (p->cur.kind == stop_tok) {
        parser_error(p, CALC_ERR_SYNTAX, p->cur.line, p->cur.col,
                     "empty expression list");
        return NULL;
    }

    first = parse_expr(p);
    if (!first || p->status != CALC_OK) return NULL;

    if (p->cur.kind != TOK_SEMI) {
        return first;
    }

    /* Consume ';' and check for trailing semicolon or more expressions. */
    parser_advance(p);
    if (p->cur.kind == stop_tok) {
        return first;
    }

    cap = 8;
    items = (calc_node_t **)malloc(cap * sizeof(*items));
    if (!items) { parser_oom(p); return NULL; }
    items[count++] = first;

    for (;;) {
        calc_node_t *e = parse_expr(p);
        if (!e || p->status != CALC_OK) {
            free(items);
            return NULL;
        }
        if (count == cap) {
            size_t new_cap = cap * 2;
            size_t bytes = 0;
            calc_node_t **tmp = NULL;
            if (!calc_mul_size(new_cap, sizeof(*tmp), &bytes)) {
                free(items);
                parser_oom(p);
                return NULL;
            }
            tmp = (calc_node_t **)realloc(items, bytes);
            if (!tmp) {
                free(items);
                parser_oom(p);
                return NULL;
            }
            items = tmp;
            cap = new_cap;
        }
        items[count++] = e;

        if (p->cur.kind == TOK_SEMI) {
            parser_advance(p);
            if (p->cur.kind == stop_tok) break;
        } else {
            break;
        }
    }

    node = prog_new_node(p->prog, NODE_EXPRLIST, items[count - 1]->is_scalar,
                         start_line, start_col);
    if (!node) {
        free(items);
        parser_oom(p);
        return NULL;
    }
    node->items = items;
    node->n_items = count;
    return node;
}

/* Level 1 (right-assoc): IDENT '=' expr | ternary_expr */
static calc_node_t *parse_expr(calc_parser_t *p) {
    if (p->status != CALC_OK) return NULL;
    if (p->cur.kind == TOK_IDENT && parser_peek2(p).kind == TOK_ASSIGN) {
        calc_tok_t id_tok = p->cur;
        int eq_line, eq_col;
        int is_scalar;
        calc_node_t *rhs = NULL;
        calc_sym_t *sym = NULL;
        calc_node_t *n = NULL;

        if (!parser_enter(p, id_tok.line, id_tok.col)) return NULL;
        is_scalar = calc_is_lower_ascii((unsigned char)id_tok.start[0]);
        parser_advance(p); /* consume IDENT */
        eq_line = p->cur.line;
        eq_col = p->cur.col;
        parser_advance(p); /* consume '=' */

        rhs = parse_expr(p);
        parser_leave(p);
        if (!rhs || p->status != CALC_OK) return NULL;

        if (is_scalar && !rhs->is_scalar) {
            parser_error(p, CALC_ERR_TYPE, eq_line, eq_col,
                         "cannot assign vector expression to scalar variable '%.*s'",
                         (int)id_tok.len, id_tok.start);
            return NULL;
        }
        if (!is_scalar && rhs->is_scalar) {
            parser_error(p, CALC_ERR_TYPE, eq_line, eq_col,
                         "cannot assign scalar expression to vector variable '%.*s'",
                         (int)id_tok.len, id_tok.start);
            return NULL;
        }

        sym = prog_intern_sym(p->prog, id_tok.start, id_tok.len, is_scalar);
        if (!sym) { parser_oom(p); return NULL; }
        sym->assigned = 1;
        if (!is_scalar && sym->slot == 0) {
            p->prog->a_reassigned = 1;
        }

        n = prog_new_node(p->prog, NODE_ASSIGN, is_scalar, eq_line, eq_col);
        if (!n) { parser_oom(p); return NULL; }
        n->sym_slot = sym->slot;
        n->sym_is_scalar = is_scalar;
        n->child[0] = rhs;
        n->n_fixed = 1;
        return n;
    }

    return parse_ternary(p);
}

/* Level 3 (right-assoc): cond '?' then_expr ':' else_expr */
static calc_node_t *parse_ternary(calc_parser_t *p) {
    calc_node_t *cond = parse_or(p);
    if (!cond || p->status != CALC_OK) return NULL;

    if (p->cur.kind == TOK_QMARK) {
        int line = p->cur.line;
        int col = p->cur.col;
        calc_node_t *t_expr = NULL;
        calc_node_t *e_expr = NULL;
        calc_node_t *n = NULL;

        if (!cond->is_scalar) {
            parser_error(p, CALC_ERR_TYPE, line, col,
                         "ternary condition must be a scalar expression");
            return NULL;
        }
        if (!parser_enter(p, line, col)) return NULL;
        parser_advance(p); /* consume '?' */
        t_expr = parse_expr(p);
        if (!t_expr || !parser_expect(p, TOK_COLON, "':'")) {
            parser_leave(p);
            return NULL;
        }
        e_expr = parse_expr(p);
        parser_leave(p);
        if (!e_expr || p->status != CALC_OK) return NULL;

        if (t_expr->is_scalar != e_expr->is_scalar) {
            parser_error(p, CALC_ERR_TYPE, line, col,
                         "ternary branches must both be scalar or both be vector");
            return NULL;
        }

        n = prog_new_node(p->prog, NODE_IFELSE, t_expr->is_scalar, line, col);
        if (!n) { parser_oom(p); return NULL; }
        n->child[0] = cond;
        n->child[1] = t_expr;
        n->child[2] = e_expr;
        n->n_fixed = 3;
        return n;
    }

    return cond;
}

/* Level 4 (left-assoc): || */
static calc_node_t *parse_or(calc_parser_t *p) {
    calc_node_t *lhs = parse_and(p);
    while (lhs && p->status == CALC_OK && p->cur.kind == TOK_OR) {
        int line = p->cur.line, col = p->cur.col;
        calc_node_t *rhs;
        parser_advance(p);
        rhs = parse_and(p);
        lhs = make_binary_scalar(p, NODE_OR, lhs, rhs, line, col, "||");
    }
    return lhs;
}

/* Level 5 (left-assoc): && */
static calc_node_t *parse_and(calc_parser_t *p) {
    calc_node_t *lhs = parse_eq(p);
    while (lhs && p->status == CALC_OK && p->cur.kind == TOK_AND) {
        int line = p->cur.line, col = p->cur.col;
        calc_node_t *rhs;
        parser_advance(p);
        rhs = parse_eq(p);
        lhs = make_binary_scalar(p, NODE_AND, lhs, rhs, line, col, "&&");
    }
    return lhs;
}

/* Level 6 (left-assoc): == != */
static calc_node_t *parse_eq(calc_parser_t *p) {
    calc_node_t *lhs = parse_rel(p);
    while (lhs && p->status == CALC_OK &&
           (p->cur.kind == TOK_EQ || p->cur.kind == TOK_NE)) {
        calc_tok_kind_t tk = p->cur.kind;
        int line = p->cur.line, col = p->cur.col;
        calc_node_t *rhs;
        parser_advance(p);
        rhs = parse_rel(p);
        lhs = make_binary_scalar(p, (tk == TOK_EQ) ? NODE_EQ : NODE_NE,
                                 lhs, rhs, line, col,
                                 (tk == TOK_EQ) ? "==" : "!=");
    }
    return lhs;
}

/* Level 7 (left-assoc): < <= > >= */
static calc_node_t *parse_rel(calc_parser_t *p) {
    calc_node_t *lhs = parse_add(p);
    while (lhs && p->status == CALC_OK &&
           (p->cur.kind == TOK_LT || p->cur.kind == TOK_LE ||
            p->cur.kind == TOK_GT || p->cur.kind == TOK_GE)) {
        calc_tok_kind_t tk = p->cur.kind;
        int line = p->cur.line, col = p->cur.col;
        calc_node_kind_t nk;
        const char *op;
        calc_node_t *rhs;
        if (tk == TOK_LT)      { nk = NODE_LT; op = "<"; }
        else if (tk == TOK_LE) { nk = NODE_LE; op = "<="; }
        else if (tk == TOK_GT) { nk = NODE_GT; op = ">"; }
        else                   { nk = NODE_GE; op = ">="; }
        parser_advance(p);
        rhs = parse_add(p);
        lhs = make_binary_scalar(p, nk, lhs, rhs, line, col, op);
    }
    return lhs;
}

/* Level 8 (left-assoc): + - */
static calc_node_t *parse_add(calc_parser_t *p) {
    calc_node_t *lhs = parse_mul(p);
    while (lhs && p->status == CALC_OK &&
           (p->cur.kind == TOK_PLUS || p->cur.kind == TOK_MINUS)) {
        calc_tok_kind_t tk = p->cur.kind;
        int line = p->cur.line, col = p->cur.col;
        calc_node_t *rhs;
        parser_advance(p);
        rhs = parse_mul(p);
        lhs = make_binary_scalar(p, (tk == TOK_PLUS) ? NODE_ADD : NODE_SUB,
                                 lhs, rhs, line, col,
                                 (tk == TOK_PLUS) ? "+" : "-");
    }
    return lhs;
}

/* Level 9 (left-assoc): * / */
static calc_node_t *parse_mul(calc_parser_t *p) {
    calc_node_t *lhs = parse_unary(p);
    while (lhs && p->status == CALC_OK &&
           (p->cur.kind == TOK_STAR || p->cur.kind == TOK_SLASH)) {
        calc_tok_kind_t tk = p->cur.kind;
        int line = p->cur.line, col = p->cur.col;
        calc_node_t *rhs;
        parser_advance(p);
        rhs = parse_unary(p);
        lhs = make_binary_scalar(p, (tk == TOK_STAR) ? NODE_MUL : NODE_DIV,
                                 lhs, rhs, line, col,
                                 (tk == TOK_STAR) ? "*" : "/");
    }
    return lhs;
}

/* Level 10 (right-assoc): unary - ! + (lower precedence than ^ so -2^2 == -4) */
static calc_node_t *parse_unary(calc_parser_t *p) {
    if (p->status != CALC_OK) return NULL;
    if (p->cur.kind == TOK_MINUS || p->cur.kind == TOK_PLUS ||
        p->cur.kind == TOK_NOT) {
        calc_tok_kind_t tk = p->cur.kind;
        int line = p->cur.line, col = p->cur.col;
        calc_node_kind_t nk;
        const char *op;
        calc_node_t *arg;
        if (tk == TOK_MINUS)     { nk = NODE_NEG; op = "-"; }
        else if (tk == TOK_PLUS) { nk = NODE_POS; op = "+"; }
        else                     { nk = NODE_NOT; op = "!"; }

        if (!parser_enter(p, line, col)) return NULL;
        parser_advance(p);
        arg = parse_unary(p);
        parser_leave(p);
        return make_unary_scalar(p, nk, arg, line, col, op);
    }
    return parse_pow(p);
}

/* Level 11 (right-assoc): ^ (2^3^2 == 512, 2^-3 == 0.125) */
static calc_node_t *parse_pow(calc_parser_t *p) {
    calc_node_t *lhs = parse_prefix(p);
    if (!lhs || p->status != CALC_OK) return NULL;

    if (p->cur.kind == TOK_CARET) {
        int line = p->cur.line, col = p->cur.col;
        calc_node_t *rhs;
        if (!parser_enter(p, line, col)) return NULL;
        parser_advance(p);
        /* RHS allows unary -, +, ! (e.g. 2^-3) as well as right-assoc ^. */
        rhs = parse_unary(p);
        parser_leave(p);
        return make_binary_scalar(p, NODE_POW, lhs, rhs, line, col, "^");
    }
    return lhs;
}

/* Helper for open-lower range `(e0 : e1)` or `(e0 : e1]` once `(` and `e0` are parsed. */
static calc_node_t *finish_range(calc_parser_t *p, calc_node_t *lo,
                                 int exact_lower, int line, int col) {
    calc_node_t *hi = NULL;
    calc_node_t *n = NULL;
    int flags = exact_lower ? CALC_RANGE_EXACT_LOWER : 0;

    if (!lo || p->status != CALC_OK) return NULL;
    if (!lo->is_scalar) {
        parser_error(p, CALC_ERR_TYPE, line, col,
                     "range lower bound must be a scalar expression");
        return NULL;
    }
    parser_advance(p); /* consume ':' */
    hi = parse_expr(p);
    if (!hi || p->status != CALC_OK) return NULL;
    if (!hi->is_scalar) {
        parser_error(p, CALC_ERR_TYPE, line, col,
                     "range upper bound must be a scalar expression");
        return NULL;
    }
    if (p->cur.kind == TOK_RBRACK) {
        flags |= CALC_RANGE_EXACT_UPPER;
        parser_advance(p);
    } else if (p->cur.kind == TOK_RPAREN) {
        parser_advance(p);
    } else {
        parser_error(p, CALC_ERR_SYNTAX, p->cur.line, p->cur.col,
                     "expected ')' or ']' to close range");
        return NULL;
    }
    n = prog_new_node(p->prog, NODE_RANGE, 0, line, col);
    if (!n) { parser_oom(p); return NULL; }
    n->flags = flags;
    n->child[0] = lo;
    n->child[1] = hi;
    n->n_fixed = 2;
    return n;
}

/* Level 12 (right-assoc): 19 unary prefix functions (tighter than ^, so sin x^2 == (sin x)^2).
 * Also handles multi-arg min(e1, e2, ...) / max(e1, e2, ...) when ',' appears inside parens. */
static calc_node_t *parse_prefix(calc_parser_t *p) {
    calc_tok_kind_t tk;
    int line, col;
    calc_node_kind_t nk;
    int is_vec_op = 0;
    const char *opname = NULL;

    if (p->status != CALC_OK) return NULL;
    tk = p->cur.kind;
    line = p->cur.line;
    col = p->cur.col;

    switch (tk) {
        case TOK_AVG:   nk = NODE_AVG;   is_vec_op = 1; opname = "avg";   break;
        case TOK_SUM:   nk = NODE_SUM;   is_vec_op = 1; opname = "sum";   break;
        case TOK_PROD:  nk = NODE_PROD;  is_vec_op = 1; opname = "prod";  break;
        case TOK_LEN:   nk = NODE_LEN;   is_vec_op = 1; opname = "len";   break;
        case TOK_MAX:   nk = NODE_MAX;   is_vec_op = 1; opname = "max";   break;
        case TOK_MIN:   nk = NODE_MIN;   is_vec_op = 1; opname = "min";   break;
        case TOK_IMAX:  nk = NODE_IMAX;  is_vec_op = 1; opname = "imax";  break;
        case TOK_IMIN:  nk = NODE_IMIN;  is_vec_op = 1; opname = "imin";  break;

        case TOK_ISNAN: nk = NODE_ISNAN; is_vec_op = 0; opname = "isnan"; break;
        case TOK_SQRT:  nk = NODE_SQRT;  is_vec_op = 0; opname = "sqrt";  break;
        case TOK_ABS:   nk = NODE_ABS;   is_vec_op = 0; opname = "abs";   break;
        case TOK_EXP:   nk = NODE_EXP;   is_vec_op = 0; opname = "exp";   break;
        case TOK_LOG:   nk = NODE_LOG;   is_vec_op = 0; opname = "log";   break;
        case TOK_SIN:   nk = NODE_SIN;   is_vec_op = 0; opname = "sin";   break;
        case TOK_COS:   nk = NODE_COS;   is_vec_op = 0; opname = "cos";   break;
        case TOK_TAN:   nk = NODE_TAN;   is_vec_op = 0; opname = "tan";   break;
        case TOK_ASIN:  nk = NODE_ASIN;  is_vec_op = 0; opname = "asin";  break;
        case TOK_ACOS:  nk = NODE_ACOS;  is_vec_op = 0; opname = "acos";  break;
        case TOK_ATAN:  nk = NODE_ATAN;  is_vec_op = 0; opname = "atan";  break;

        default:
            return parse_postfix(p);
    }

    if (!parser_enter(p, line, col)) return NULL;
    parser_advance(p); /* consume prefix op keyword */

    /* Special handling for min(...) / max(...) to allow multi-arg scalar min(a, b, ...)
     * while preserving min(V), min(0:5), min(0:5], and rejecting single-arg min(scalar). */
    if ((tk == TOK_MIN || tk == TOK_MAX) && p->cur.kind == TOK_LPAREN) {
        int lp_line = p->cur.line, lp_col = p->cur.col;
        calc_node_t *e0 = NULL;
        parser_advance(p); /* consume '(' */
        if (p->cur.kind == TOK_RPAREN) {
            parser_leave(p);
            parser_error(p, CALC_ERR_SYNTAX, p->cur.line, p->cur.col,
                         "'%s()' requires at least one argument", opname);
            return NULL;
        }
        e0 = parse_expr(p);
        if (!e0 || p->status != CALC_OK) {
            parser_leave(p);
            return NULL;
        }
        if (p->cur.kind == TOK_COLON) {
            /* Open-lower range vector: min(a : b) or min(a : b] */
            calc_node_t *rng = finish_range(p, e0, 0, lp_line, lp_col);
            parser_leave(p);
            return make_unary_vector_reduction(p, nk, rng, line, col, opname);
        }
        if (p->cur.kind == TOK_COMMA) {
            /* Multi-arg scalar min(e0, e1, ...) / max(e0, e1, ...) */
            calc_node_t **items = NULL;
            size_t count = 0, cap = 4;
            calc_node_t *vec = NULL;
            if (!e0->is_scalar) {
                parser_leave(p);
                parser_error(p, CALC_ERR_TYPE, line, col,
                             "multi-argument '%s(...)' requires scalar arguments",
                             opname);
                return NULL;
            }
            items = (calc_node_t **)malloc(cap * sizeof(*items));
            if (!items) { parser_leave(p); parser_oom(p); return NULL; }
            items[count++] = e0;

            while (p->cur.kind == TOK_COMMA) {
                calc_node_t *ek = NULL;
                parser_advance(p);
                ek = parse_expr(p);
                if (!ek || p->status != CALC_OK) {
                    free(items);
                    parser_leave(p);
                    return NULL;
                }
                if (!ek->is_scalar) {
                    free(items);
                    parser_leave(p);
                    parser_error(p, CALC_ERR_TYPE, line, col,
                                 "multi-argument '%s(...)' requires scalar arguments",
                                 opname);
                    return NULL;
                }
                if (count == cap) {
                    size_t new_cap = cap * 2;
                    size_t bytes = 0;
                    calc_node_t **tmp = NULL;
                    if (!calc_mul_size(new_cap, sizeof(*tmp), &bytes)) {
                        free(items);
                        parser_leave(p);
                        parser_oom(p);
                        return NULL;
                    }
                    tmp = (calc_node_t **)realloc(items, bytes);
                    if (!tmp) {
                        free(items);
                        parser_leave(p);
                        parser_oom(p);
                        return NULL;
                    }
                    items = tmp;
                    cap = new_cap;
                }
                items[count++] = ek;
            }
            if (!parser_expect(p, TOK_RPAREN, "')'")) {
                free(items);
                parser_leave(p);
                return NULL;
            }
            vec = prog_new_node(p->prog, NODE_VEC, 0, lp_line, lp_col);
            if (!vec) {
                free(items);
                parser_leave(p);
                parser_oom(p);
                return NULL;
            }
            vec->items = items;
            vec->n_items = count;
            parser_leave(p);
            return make_unary_vector_reduction(p, nk, vec, line, col, opname);
        }
        /* Single parenthesized argument: min(e0) — e0 must be a vector! */
        if (!parser_expect(p, TOK_RPAREN, "')'")) {
            parser_leave(p);
            return NULL;
        }
        parser_leave(p);
        return make_unary_vector_reduction(p, nk, e0, line, col, opname);
    }

    /* Normal prefix operand: allow leading unary -/+/! (e.g. sin -x) as in gram.y,
     * otherwise parse_prefix (so sin cos 0, sin A[0], sin x^2 -> (sin x)^2). */
    {
        calc_node_t *arg = NULL;
        if (p->cur.kind == TOK_MINUS || p->cur.kind == TOK_PLUS ||
            p->cur.kind == TOK_NOT) {
            arg = parse_unary(p);
        } else {
            arg = parse_prefix(p);
        }
        parser_leave(p);
        if (is_vec_op) {
            return make_unary_vector_reduction(p, nk, arg, line, col, opname);
        }
        return make_unary_scalar(p, nk, arg, line, col, opname);
    }
}

/* Level 13: indexing expr '[' expr ']' */
static calc_node_t *parse_postfix(calc_parser_t *p) {
    calc_node_t *base = parse_primary(p);
    while (base && p->status == CALC_OK && p->cur.kind == TOK_LBRACK) {
        int line = p->cur.line, col = p->cur.col;
        calc_node_t *idx = NULL;
        calc_node_t *n = NULL;
        if (base->is_scalar) {
            parser_error(p, CALC_ERR_TYPE, line, col,
                         "cannot index a scalar expression");
            return NULL;
        }
        if (!parser_enter(p, line, col)) return NULL;
        parser_advance(p); /* consume '[' */
        idx = parse_expr(p);
        if (!idx || !parser_expect(p, TOK_RBRACK, "']'")) {
            parser_leave(p);
            return NULL;
        }
        parser_leave(p);
        if (!idx->is_scalar) {
            parser_error(p, CALC_ERR_TYPE, line, col,
                         "vector index must be a scalar expression");
            return NULL;
        }
        n = prog_new_node(p->prog, NODE_INDEX, 1, line, col);
        if (!n) { parser_oom(p); return NULL; }
        n->child[0] = base;
        n->child[1] = idx;
        n->n_fixed = 2;
        base = n;
    }
    return base;
}

static calc_node_t *parse_let(calc_parser_t *p, int line, int col) {
    calc_let_bind_t *binds = NULL;
    size_t count = 0, cap = 4;
    calc_node_t *body = NULL;
    calc_node_t *n = NULL;

    binds = (calc_let_bind_t *)malloc(cap * sizeof(*binds));
    if (!binds) { parser_oom(p); return NULL; }

    for (;;) {
        calc_tok_t id_tok;
        int is_scalar;
        calc_node_t *val = NULL;
        calc_sym_t *sym = NULL;

        if (p->cur.kind != TOK_IDENT) {
            free(binds);
            parser_error(p, CALC_ERR_SYNTAX, p->cur.line, p->cur.col,
                         "expected identifier in 'let' binding");
            return NULL;
        }
        id_tok = p->cur;
        is_scalar = calc_is_lower_ascii((unsigned char)id_tok.start[0]);
        parser_advance(p);

        if (!parser_expect(p, TOK_ASSIGN, "'='")) {
            free(binds);
            return NULL;
        }
        val = parse_expr(p);
        if (!val || p->status != CALC_OK) {
            free(binds);
            return NULL;
        }
        if (is_scalar && !val->is_scalar) {
            free(binds);
            parser_error(p, CALC_ERR_TYPE, id_tok.line, id_tok.col,
                         "cannot bind vector expression to scalar variable '%.*s'",
                         (int)id_tok.len, id_tok.start);
            return NULL;
        }
        if (!is_scalar && val->is_scalar) {
            free(binds);
            parser_error(p, CALC_ERR_TYPE, id_tok.line, id_tok.col,
                         "cannot bind scalar expression to vector variable '%.*s'",
                         (int)id_tok.len, id_tok.start);
            return NULL;
        }

        sym = prog_intern_sym(p->prog, id_tok.start, id_tok.len, is_scalar);
        if (!sym) { free(binds); parser_oom(p); return NULL; }
        sym->assigned = 1;
        if (!is_scalar && sym->slot == 0) {
            p->prog->a_reassigned = 1;
        }

        if (count == cap) {
            size_t new_cap = cap * 2;
            size_t bytes = 0;
            calc_let_bind_t *tmp = NULL;
            if (!calc_mul_size(new_cap, sizeof(*tmp), &bytes)) {
                free(binds);
                parser_oom(p);
                return NULL;
            }
            tmp = (calc_let_bind_t *)realloc(binds, bytes);
            if (!tmp) { free(binds); parser_oom(p); return NULL; }
            binds = tmp;
            cap = new_cap;
        }
        binds[count].sym_slot = sym->slot;
        binds[count].sym_is_scalar = is_scalar;
        binds[count].expr = val;
        count++;

        if (p->cur.kind == TOK_COMMA) {
            parser_advance(p);
            continue;
        }
        if (p->cur.kind == TOK_IN) {
            parser_advance(p);
            break;
        }
        free(binds);
        parser_error(p, CALC_ERR_SYNTAX, p->cur.line, p->cur.col,
                     "expected ',' or 'in' in 'let' expression");
        return NULL;
    }

    body = parse_expr(p);
    if (!body || p->status != CALC_OK) {
        free(binds);
        return NULL;
    }

    n = prog_new_node(p->prog, NODE_LET, body->is_scalar, line, col);
    if (!n) {
        free(binds);
        parser_oom(p);
        return NULL;
    }
    n->bindings = binds;
    n->n_bindings = count;
    n->child[0] = body;
    n->n_fixed = 1;
    return n;
}

static calc_node_t *parse_primary(calc_parser_t *p) {
    int line, col;
    if (p->status != CALC_OK) return NULL;
    line = p->cur.line;
    col = p->cur.col;

    switch (p->cur.kind) {
        case TOK_REAL: {
            calc_node_t *n = prog_new_node(p->prog, NODE_REAL, 1, line, col);
            if (!n) { parser_oom(p); return NULL; }
            n->real_val = p->cur.real_val;
            parser_advance(p);
            return n;
        }

        case TOK_NAN: {
            calc_node_t *n = prog_new_node(p->prog, NODE_NAN, 1, line, col);
            if (!n) { parser_oom(p); return NULL; }
            parser_advance(p);
            return n;
        }

        case TOK_IDENT: {
            calc_tok_t id_tok = p->cur;
            /* Contextual paren-only extension functions: ONLY when followed by '('. */
            if (parser_peek2(p).kind == TOK_LPAREN) {
                const calc_ext_fn_t *fn = lookup_ext_func(id_tok.start, id_tok.len);
                int lp_line, lp_col;

                if (!fn) {
                    parser_error(p, CALC_ERR_SYNTAX, line, col,
                                 "unknown function '%.*s'",
                                 (int)id_tok.len, id_tok.start);
                    return NULL;
                }
                if (!parser_enter(p, line, col)) return NULL;
                parser_advance(p); /* consume name */
                lp_line = p->cur.line;
                lp_col = p->cur.col;
                parser_advance(p); /* consume '(' */

                if (fn->sig == EXT_VEC_OR_MULTI) {
                    /* Vector reduction with multi-arg scalar sugar: std(...), median(...) */
                    calc_node_t *e0 = NULL;
                    if (p->cur.kind == TOK_RPAREN) {
                        parser_leave(p);
                        parser_error(p, CALC_ERR_SYNTAX, p->cur.line, p->cur.col,
                                     "'%s()' requires at least one argument", fn->name);
                        return NULL;
                    }
                    e0 = parse_expr(p);
                    if (!e0 || p->status != CALC_OK) {
                        parser_leave(p);
                        return NULL;
                    }
                    if (p->cur.kind == TOK_COLON) {
                        calc_node_t *rng = finish_range(p, e0, 0, lp_line, lp_col);
                        parser_leave(p);
                        return make_unary_vector_reduction(p, fn->kind, rng,
                                                           line, col, fn->name);
                    }
                    if (p->cur.kind == TOK_COMMA) {
                        calc_node_t **items = NULL;
                        size_t count = 0, cap = 4;
                        calc_node_t *vec = NULL;
                        if (!e0->is_scalar) {
                            parser_leave(p);
                            parser_error(p, CALC_ERR_TYPE, line, col,
                                         "multi-argument '%s(...)' requires scalar arguments",
                                         fn->name);
                            return NULL;
                        }
                        items = (calc_node_t **)malloc(cap * sizeof(*items));
                        if (!items) { parser_leave(p); parser_oom(p); return NULL; }
                        items[count++] = e0;

                        while (p->cur.kind == TOK_COMMA) {
                            calc_node_t *ek = NULL;
                            parser_advance(p);
                            ek = parse_expr(p);
                            if (!ek || p->status != CALC_OK) {
                                free(items);
                                parser_leave(p);
                                return NULL;
                            }
                            if (!ek->is_scalar) {
                                free(items);
                                parser_leave(p);
                                parser_error(p, CALC_ERR_TYPE, line, col,
                                             "multi-argument '%s(...)' requires scalar arguments",
                                             fn->name);
                                return NULL;
                            }
                            if (count >= CALC_MAX_VEC_LEN) {
                                free(items);
                                parser_leave(p);
                                parser_error(p, CALC_ERR_SYNTAX, line, col,
                                             "multi-argument '%s(...)' exceeds maximum length",
                                             fn->name);
                                return NULL;
                            }
                            if (count == cap) {
                                size_t new_cap = cap * 2;
                                size_t bytes = 0;
                                calc_node_t **tmp = NULL;
                                if (!calc_mul_size(new_cap, sizeof(*tmp), &bytes)) {
                                    free(items);
                                    parser_leave(p);
                                    parser_oom(p);
                                    return NULL;
                                }
                                tmp = (calc_node_t **)realloc(items, bytes);
                                if (!tmp) {
                                    free(items);
                                    parser_leave(p);
                                    parser_oom(p);
                                    return NULL;
                                }
                                items = tmp;
                                cap = new_cap;
                            }
                            items[count++] = ek;
                        }
                        if (!parser_expect(p, TOK_RPAREN, "')'")) {
                            free(items);
                            parser_leave(p);
                            return NULL;
                        }
                        vec = prog_new_node(p->prog, NODE_VEC, 0, lp_line, lp_col);
                        if (!vec) {
                            free(items);
                            parser_leave(p);
                            parser_oom(p);
                            return NULL;
                        }
                        vec->items = items;
                        vec->n_items = count;
                        parser_leave(p);
                        return make_unary_vector_reduction(p, fn->kind, vec,
                                                           line, col, fn->name);
                    }
                    if (!parser_expect(p, TOK_RPAREN, "')'")) {
                        parser_leave(p);
                        return NULL;
                    }
                    parser_leave(p);
                    return make_unary_vector_reduction(p, fn->kind, e0,
                                                       line, col, fn->name);
                } else if (fn->sig == EXT_VEC_SCALAR) {
                    /* 1 vector arg + 1 scalar arg: perc(V, p) */
                    calc_node_t *varg = NULL;
                    calc_node_t *sarg = NULL;
                    calc_node_t *n = NULL;
                    varg = parse_expr(p);
                    if (!varg || p->status != CALC_OK) {
                        parser_leave(p);
                        return NULL;
                    }
                    if (varg->is_scalar) {
                        parser_leave(p);
                        parser_error(p, CALC_ERR_TYPE, line, col,
                                     "argument 1 of '%s' must be a vector", fn->name);
                        return NULL;
                    }
                    if (!parser_expect(p, TOK_COMMA, "','")) {
                        parser_leave(p);
                        return NULL;
                    }
                    sarg = parse_expr(p);
                    if (!sarg || p->status != CALC_OK) {
                        parser_leave(p);
                        return NULL;
                    }
                    if (!sarg->is_scalar) {
                        parser_leave(p);
                        parser_error(p, CALC_ERR_TYPE, line, col,
                                     "argument 2 of '%s' must be scalar", fn->name);
                        return NULL;
                    }
                    if (!parser_expect(p, TOK_RPAREN, "')'")) {
                        parser_leave(p);
                        return NULL;
                    }
                    parser_leave(p);
                    n = prog_new_node(p->prog, fn->kind, 1, line, col);
                    if (!n) { parser_oom(p); return NULL; }
                    n->child[0] = varg;
                    n->child[1] = sarg;
                    n->n_fixed = 2;
                    return n;
                } else {
                    /* 0, 1, or 2 scalar arguments */
                    calc_node_t *args[2] = { NULL, NULL };
                    calc_node_t *n = NULL;
                    int i;
                    for (i = 0; i < fn->arity; i++) {
                        if (i > 0 && !parser_expect(p, TOK_COMMA, "','")) {
                            parser_leave(p);
                            return NULL;
                        }
                        args[i] = parse_expr(p);
                        if (!args[i] || p->status != CALC_OK) {
                            parser_leave(p);
                            return NULL;
                        }
                        if (!args[i]->is_scalar) {
                            parser_leave(p);
                            parser_error(p, CALC_ERR_TYPE, line, col,
                                         "argument %d of '%s' must be scalar",
                                         i + 1, fn->name);
                            return NULL;
                        }
                    }
                    if (!parser_expect(p, TOK_RPAREN, "')'")) {
                        parser_leave(p);
                        return NULL;
                    }
                    parser_leave(p);

                    n = prog_new_node(p->prog, fn->kind, 1, line, col);
                    if (!n) { parser_oom(p); return NULL; }
                    for (i = 0; i < fn->arity; i++) n->child[i] = args[i];
                    n->n_fixed = fn->arity;
                    return n;
                }
            }

            /* Variable reference. */
            {
                int is_scalar = calc_is_lower_ascii((unsigned char)id_tok.start[0]);
                calc_sym_t *sym = prog_find_sym(p->prog, id_tok.start, id_tok.len, is_scalar);
                calc_node_t *n = NULL;
                if (!sym || !sym->assigned) {
                    parser_error(p, CALC_ERR_SYNTAX, line, col,
                                 "undefined or unassigned variable '%.*s'",
                                 (int)id_tok.len, id_tok.start);
                    return NULL;
                }
                parser_advance(p);
                n = prog_new_node(p->prog, NODE_IDENT, is_scalar, line, col);
                if (!n) { parser_oom(p); return NULL; }
                n->sym_slot = sym->slot;
                n->sym_is_scalar = is_scalar;
                return n;
            }
        }

        case TOK_CLAMP:
        case TOK_SEGMENT: {
            calc_node_kind_t nk = (p->cur.kind == TOK_CLAMP) ? NODE_CLAMP : NODE_SEGMENT;
            const char *fname = (p->cur.kind == TOK_CLAMP) ? "clamp" : "segment";
            calc_node_t *a0 = NULL, *a1 = NULL, *a2 = NULL, *n = NULL;
            if (!parser_enter(p, line, col)) return NULL;
            parser_advance(p);
            if (!parser_expect(p, TOK_LPAREN, "'('")) { parser_leave(p); return NULL; }
            a0 = parse_expr(p);
            if (!a0 || !parser_expect(p, TOK_COMMA, "','")) { parser_leave(p); return NULL; }
            a1 = parse_expr(p);
            if (!a1 || !parser_expect(p, TOK_COMMA, "','")) { parser_leave(p); return NULL; }
            a2 = parse_expr(p);
            if (!a2 || !parser_expect(p, TOK_RPAREN, "')'")) { parser_leave(p); return NULL; }
            parser_leave(p);
            if (!a0->is_scalar || !a1->is_scalar || !a2->is_scalar) {
                parser_error(p, CALC_ERR_TYPE, line, col,
                             "'%s' requires three scalar arguments", fname);
                return NULL;
            }
            n = prog_new_node(p->prog, nk, 1, line, col);
            if (!n) { parser_oom(p); return NULL; }
            n->child[0] = a0;
            n->child[1] = a1;
            n->child[2] = a2;
            n->n_fixed = 3;
            return n;
        }

        case TOK_LPAREN: {
            /* Either `( expr )`, `( expr : expr )`, or `( expr : expr ]`. */
            calc_node_t *e = NULL;
            if (!parser_enter(p, line, col)) return NULL;
            parser_advance(p); /* consume '(' */
            e = parse_expr(p);
            if (!e || p->status != CALC_OK) { parser_leave(p); return NULL; }
            if (p->cur.kind == TOK_COLON) {
                calc_node_t *rng = finish_range(p, e, 0, line, col);
                parser_leave(p);
                return rng;
            }
            if (!parser_expect(p, TOK_RPAREN, "')'")) { parser_leave(p); return NULL; }
            parser_leave(p);
            return e;
        }

        case TOK_LBRACK: {
            /* Either `[ expr : expr )`, `[ expr : expr ]`, or `[ e1, e2, ... ]`. */
            calc_node_t *e0 = NULL;
            calc_node_t **items = NULL;
            size_t count = 0, cap = 4;
            calc_node_t *n = NULL;

            if (!parser_enter(p, line, col)) return NULL;
            parser_advance(p); /* consume '[' */
            if (p->cur.kind == TOK_RBRACK) {
                parser_leave(p);
                parser_error(p, CALC_ERR_SYNTAX, p->cur.line, p->cur.col,
                             "empty vector literal '[]' is not allowed");
                return NULL;
            }
            e0 = parse_expr(p);
            if (!e0 || p->status != CALC_OK) { parser_leave(p); return NULL; }

            if (p->cur.kind == TOK_COLON) {
                calc_node_t *rng = finish_range(p, e0, 1, line, col);
                parser_leave(p);
                return rng;
            }

            if (!e0->is_scalar) {
                parser_leave(p);
                parser_error(p, CALC_ERR_TYPE, line, col,
                             "vector literal elements must be scalar");
                return NULL;
            }

            items = (calc_node_t **)malloc(cap * sizeof(*items));
            if (!items) { parser_leave(p); parser_oom(p); return NULL; }
            items[count++] = e0;

            while (p->cur.kind == TOK_COMMA) {
                calc_node_t *ek = NULL;
                parser_advance(p);
                ek = parse_expr(p);
                if (!ek || p->status != CALC_OK) {
                    free(items);
                    parser_leave(p);
                    return NULL;
                }
                if (!ek->is_scalar) {
                    free(items);
                    parser_leave(p);
                    parser_error(p, CALC_ERR_TYPE, line, col,
                                 "vector literal elements must be scalar");
                    return NULL;
                }
                if (count >= CALC_MAX_VEC_LEN) {
                    free(items);
                    parser_leave(p);
                    parser_error(p, CALC_ERR_SYNTAX, line, col,
                                 "vector literal exceeds maximum length");
                    return NULL;
                }
                if (count == cap) {
                    size_t new_cap = cap * 2;
                    size_t bytes = 0;
                    calc_node_t **tmp = NULL;
                    if (!calc_mul_size(new_cap, sizeof(*tmp), &bytes)) {
                        free(items);
                        parser_leave(p);
                        parser_oom(p);
                        return NULL;
                    }
                    tmp = (calc_node_t **)realloc(items, bytes);
                    if (!tmp) {
                        free(items);
                        parser_leave(p);
                        parser_oom(p);
                        return NULL;
                    }
                    items = tmp;
                    cap = new_cap;
                }
                items[count++] = ek;
            }

            if (!parser_expect(p, TOK_RBRACK, "']'")) {
                free(items);
                parser_leave(p);
                return NULL;
            }
            parser_leave(p);

            n = prog_new_node(p->prog, NODE_VEC, 0, line, col);
            if (!n) { free(items); parser_oom(p); return NULL; }
            n->items = items;
            n->n_items = count;
            return n;
        }

        case TOK_LBRACE: {
            /* LL(2): `{ IDENT in vec | body }` vs `{ exprlist }`. */
            if (!parser_enter(p, line, col)) return NULL;
            parser_advance(p); /* consume '{' */
            if (p->cur.kind == TOK_IDENT && parser_peek2(p).kind == TOK_IN) {
                calc_tok_t id_tok = p->cur;
                calc_node_t *vec_expr = NULL;
                calc_node_t *body_expr = NULL;
                calc_sym_t *sym = NULL;
                calc_node_t *n = NULL;

                if (!calc_is_lower_ascii((unsigned char)id_tok.start[0])) {
                    parser_leave(p);
                    parser_error(p, CALC_ERR_TYPE, id_tok.line, id_tok.col,
                                 "comprehension index '%.*s' must be a scalar (lowercase) variable",
                                 (int)id_tok.len, id_tok.start);
                    return NULL;
                }
                parser_advance(p); /* consume IDENT */
                parser_advance(p); /* consume 'in' */

                vec_expr = parse_expr(p);
                if (!vec_expr || p->status != CALC_OK) { parser_leave(p); return NULL; }
                if (vec_expr->is_scalar) {
                    parser_leave(p);
                    parser_error(p, CALC_ERR_TYPE, line, col,
                                 "comprehension source must be a vector expression");
                    return NULL;
                }
                if (!parser_expect(p, TOK_PIPE, "'|'")) { parser_leave(p); return NULL; }

                sym = prog_intern_sym(p->prog, id_tok.start, id_tok.len, 1);
                if (!sym) { parser_leave(p); parser_oom(p); return NULL; }
                sym->assigned = 1;

                body_expr = parse_expr(p);
                if (!body_expr || p->status != CALC_OK) { parser_leave(p); return NULL; }
                if (!body_expr->is_scalar) {
                    parser_leave(p);
                    parser_error(p, CALC_ERR_TYPE, line, col,
                                 "comprehension body must be a scalar expression");
                    return NULL;
                }
                if (!parser_expect(p, TOK_RBRACE, "'}'")) { parser_leave(p); return NULL; }
                parser_leave(p);

                n = prog_new_node(p->prog, NODE_GEN, 0, line, col);
                if (!n) { parser_oom(p); return NULL; }
                n->sym_slot = sym->slot;
                n->sym_is_scalar = 1;
                n->child[0] = vec_expr;
                n->child[1] = body_expr;
                n->n_fixed = 2;
                return n;
            } else {
                calc_node_t *blk = parse_exprlist(p, TOK_RBRACE);
                if (!blk || !parser_expect(p, TOK_RBRACE, "'}'")) {
                    parser_leave(p);
                    return NULL;
                }
                parser_leave(p);
                return blk;
            }
        }

        case TOK_IF: {
            calc_node_t *cond = NULL;
            calc_node_t *t_expr = NULL;
            calc_node_t *e_expr = NULL;
            calc_node_t *n = NULL;
            if (!parser_enter(p, line, col)) return NULL;
            parser_advance(p); /* consume 'if' */
            if (!parser_expect(p, TOK_LPAREN, "'('")) { parser_leave(p); return NULL; }
            cond = parse_expr(p);
            if (!cond || !parser_expect(p, TOK_RPAREN, "')'")) {
                parser_leave(p);
                return NULL;
            }
            if (!cond->is_scalar) {
                parser_leave(p);
                parser_error(p, CALC_ERR_TYPE, line, col,
                             "'if' condition must be a scalar expression");
                return NULL;
            }
            t_expr = parse_expr(p);
            if (!t_expr || p->status != CALC_OK) { parser_leave(p); return NULL; }

            if (p->cur.kind == TOK_ELSE) {
                parser_advance(p);
                e_expr = parse_expr(p);
                if (!e_expr || p->status != CALC_OK) { parser_leave(p); return NULL; }
                if (t_expr->is_scalar != e_expr->is_scalar) {
                    parser_leave(p);
                    parser_error(p, CALC_ERR_TYPE, line, col,
                                 "'if' and 'else' branches must both be scalar or both be vector");
                    return NULL;
                }
            }
            parser_leave(p);

            n = prog_new_node(p->prog, NODE_IFELSE, t_expr->is_scalar, line, col);
            if (!n) { parser_oom(p); return NULL; }
            n->child[0] = cond;
            n->child[1] = t_expr;
            if (e_expr) {
                n->child[2] = e_expr;
                n->n_fixed = 3;
            } else {
                n->n_fixed = 2;
            }
            return n;
        }

        case TOK_FOR: {
            calc_tok_t id_tok;
            calc_node_t *vec_expr = NULL;
            calc_node_t *body_expr = NULL;
            calc_sym_t *sym = NULL;
            calc_node_t *n = NULL;

            if (!parser_enter(p, line, col)) return NULL;
            parser_advance(p); /* consume 'for' */
            if (!parser_expect(p, TOK_LBRACE, "'{'")) { parser_leave(p); return NULL; }
            if (p->cur.kind != TOK_IDENT) {
                parser_leave(p);
                parser_error(p, CALC_ERR_SYNTAX, p->cur.line, p->cur.col,
                             "expected loop variable identifier after 'for {'");
                return NULL;
            }
            id_tok = p->cur;
            if (!calc_is_lower_ascii((unsigned char)id_tok.start[0])) {
                parser_leave(p);
                parser_error(p, CALC_ERR_TYPE, id_tok.line, id_tok.col,
                             "for-loop variable '%.*s' must be scalar (lowercase)",
                             (int)id_tok.len, id_tok.start);
                return NULL;
            }
            parser_advance(p); /* consume IDENT */
            if (!parser_expect(p, TOK_IN, "'in'")) { parser_leave(p); return NULL; }
            vec_expr = parse_expr(p);
            if (!vec_expr || p->status != CALC_OK) { parser_leave(p); return NULL; }
            if (vec_expr->is_scalar) {
                parser_leave(p);
                parser_error(p, CALC_ERR_TYPE, line, col,
                             "for-loop source must be a vector expression");
                return NULL;
            }
            if (!parser_expect(p, TOK_RBRACE, "'}'")) { parser_leave(p); return NULL; }

            sym = prog_intern_sym(p->prog, id_tok.start, id_tok.len, 1);
            if (!sym) { parser_leave(p); parser_oom(p); return NULL; }
            sym->assigned = 1;

            body_expr = parse_expr(p);
            parser_leave(p);
            if (!body_expr || p->status != CALC_OK) return NULL;

            n = prog_new_node(p->prog, NODE_FOR, 1, line, col);
            if (!n) { parser_oom(p); return NULL; }
            n->sym_slot = sym->slot;
            n->sym_is_scalar = 1;
            n->child[0] = vec_expr;
            n->child[1] = body_expr;
            n->n_fixed = 2;
            return n;
        }

        case TOK_LET: {
            calc_node_t *n = NULL;
            if (!parser_enter(p, line, col)) return NULL;
            parser_advance(p); /* consume 'let' */
            n = parse_let(p, line, col);
            parser_leave(p);
            return n;
        }

        case TOK_EOF:
            parser_error(p, CALC_ERR_SYNTAX, line, col,
                         "unexpected end of expression");
            return NULL;

        default:
            parser_error(p, CALC_ERR_SYNTAX, line, col,
                         "unexpected token '%.*s'",
                         (int)p->cur.len, p->cur.start);
            return NULL;
    }
}

calc_program_t *calc_compile(const char *expr, int n_inputs,
                             int require_scalar_result,
                             char *errbuf, size_t errbuf_len) {
    calc_program_t *prog = NULL;
    calc_parser_t parser;
    calc_sym_t *sym_a = NULL;

    if (errbuf && errbuf_len > 0) errbuf[0] = '\0';

    if (!expr) {
        calc_write_err(errbuf, errbuf_len, "expression string is NULL");
        return NULL;
    }
    if (n_inputs < 1) {
        calc_write_err(errbuf, errbuf_len, "n_inputs must be >= 1 (got %d)", n_inputs);
        return NULL;
    }

    prog = (calc_program_t *)calloc(1, sizeof(*prog));
    if (!prog) {
        calc_write_err(errbuf, errbuf_len, "out of memory");
        return NULL;
    }
    prog->n_inputs = n_inputs;

    /* Predefine vector symbol A at vector slot 0. */
    sym_a = prog_intern_sym(prog, "A", 1, 0);
    if (!sym_a) {
        calc_write_err(errbuf, errbuf_len, "out of memory");
        calc_program_free(prog);
        return NULL;
    }
    sym_a->assigned = 1;

    memset(&parser, 0, sizeof(parser));
    lexer_init(&parser.lex, expr);
    parser.prog = prog;
    parser.status = CALC_OK;
    parser.errbuf = errbuf;
    parser.errbuf_len = errbuf_len;

    parser_advance(&parser);
    if (parser.status != CALC_OK) {
        calc_program_free(prog);
        return NULL;
    }
    if (parser.cur.kind == TOK_EOF) {
        calc_write_err(errbuf, errbuf_len, "empty expression");
        calc_program_free(prog);
        return NULL;
    }

    prog->root = parse_exprlist(&parser, TOK_EOF);
    if (parser.status != CALC_OK || !prog->root) {
        calc_program_free(prog);
        return NULL;
    }

    if (parser.cur.kind != TOK_EOF) {
        parser_error(&parser, CALC_ERR_SYNTAX, parser.cur.line, parser.cur.col,
                     "unexpected trailing token '%.*s'",
                     (int)parser.cur.len, parser.cur.start);
        calc_program_free(prog);
        return NULL;
    }

    if (require_scalar_result && !prog->root->is_scalar) {
        calc_write_err(errbuf, errbuf_len,
                       "top-level expression must evaluate to a scalar, not a vector");
        calc_program_free(prog);
        return NULL;
    }

    return prog;
}

/* =========================================================================
 * AST Dumper (calc_program_dump)
 * ========================================================================= */

typedef struct {
    char *data;
    size_t len;
    size_t cap;
    int oom;
} calc_strbuf_t;

static void sb_appendf(calc_strbuf_t *sb, const char *fmt, ...) {
    va_list ap, ap2;
    int need;
    if (sb->oom) return;
    va_start(ap, fmt);
    va_copy(ap2, ap);
    need = vsnprintf(NULL, 0, fmt, ap);
    va_end(ap);
    if (need < 0) {
        va_end(ap2);
        sb->oom = 1;
        return;
    }
    if (sb->len + (size_t)need + 1 > sb->cap) {
        size_t new_cap = (sb->cap == 0) ? 256 : sb->cap;
        char *tmp = NULL;
        while (new_cap < sb->len + (size_t)need + 1) {
            if (new_cap > ((size_t)-1) / 2) {
                va_end(ap2);
                sb->oom = 1;
                return;
            }
            new_cap *= 2;
        }
        tmp = (char *)realloc(sb->data, new_cap);
        if (!tmp) {
            va_end(ap2);
            sb->oom = 1;
            return;
        }
        sb->data = tmp;
        sb->cap = new_cap;
    }
    (void)vsnprintf(sb->data + sb->len, (size_t)need + 1, fmt, ap2);
    va_end(ap2);
    sb->len += (size_t)need;
}

static const char *node_kind_name(calc_node_kind_t k) {
    switch (k) {
        case NODE_REAL:     return "REAL";
        case NODE_NAN:      return "NAN";
        case NODE_IDENT:    return "IDENT";
        case NODE_EXPRLIST: return "EXPRLIST";
        case NODE_ASSIGN:   return "ASSIGN";
        case NODE_LET:      return "LET";
        case NODE_IFELSE:   return "IFELSE";
        case NODE_FOR:      return "FOR";
        case NODE_VEC:      return "VEC";
        case NODE_RANGE:    return "RANGE";
        case NODE_GEN:      return "GEN";
        case NODE_INDEX:    return "INDEX";
        case NODE_ADD:      return "ADD";
        case NODE_SUB:      return "SUB";
        case NODE_MUL:      return "MUL";
        case NODE_DIV:      return "DIV";
        case NODE_POW:      return "POW";
        case NODE_MOD:      return "MOD";
        case NODE_REM:      return "REM";
        case NODE_THR:      return "THR";
        case NODE_UTHR:     return "UTHR";
        case NODE_MAS:      return "MAS";
        case NODE_ATAN2:    return "ATAN2";
        case NODE_LT:       return "LT";
        case NODE_LE:       return "LE";
        case NODE_GT:       return "GT";
        case NODE_GE:       return "GE";
        case NODE_EQ:       return "EQ";
        case NODE_NE:       return "NE";
        case NODE_AND:      return "AND";
        case NODE_OR:       return "OR";
        case NODE_RAND:     return "RAND";
        case NODE_RANDN:    return "RANDN";
        case NODE_NEG:      return "NEG";
        case NODE_POS:      return "POS";
        case NODE_NOT:      return "NOT";
        case NODE_ISNAN:    return "ISNAN";
        case NODE_ISINF:    return "ISINF";
        case NODE_ISFINITE: return "ISFINITE";
        case NODE_NAN_ZERO: return "NAN_ZERO";
        case NODE_NANM:     return "NANM";
        case NODE_ABS:      return "ABS";
        case NODE_SQRT:     return "SQRT";
        case NODE_SQR:      return "SQR";
        case NODE_RECIP:    return "RECIP";
        case NODE_BIN:      return "BIN";
        case NODE_BINV:     return "BINV";
        case NODE_EXP:      return "EXP";
        case NODE_LOG:      return "LOG";
        case NODE_LOG10:    return "LOG10";
        case NODE_SIN:      return "SIN";
        case NODE_COS:      return "COS";
        case NODE_TAN:      return "TAN";
        case NODE_ASIN:     return "ASIN";
        case NODE_ACOS:     return "ACOS";
        case NODE_ATAN:     return "ATAN";
        case NODE_SINH:     return "SINH";
        case NODE_COSH:     return "COSH";
        case NODE_TANH:     return "TANH";
        case NODE_FLOOR:    return "FLOOR";
        case NODE_CEIL:     return "CEIL";
        case NODE_ROUND:    return "ROUND";
        case NODE_TRUNC:    return "TRUNC";
        case NODE_H2C:      return "H2C";
        case NODE_C2H:      return "C2H";
        case NODE_ZTOP:     return "ZTOP";
        case NODE_ZTOPC:    return "ZTOPC";
        case NODE_PTOZ:     return "PTOZ";
        case NODE_PTOZC:    return "PTOZC";
        case NODE_CLAMP:    return "CLAMP";
        case NODE_SEGMENT:  return "SEGMENT";
        case NODE_LEN:      return "LEN";
        case NODE_SUM:      return "SUM";
        case NODE_PROD:     return "PROD";
        case NODE_AVG:      return "AVG";
        case NODE_MAX:      return "MAX";
        case NODE_MIN:      return "MIN";
        case NODE_IMAX:     return "IMAX";
        case NODE_IMIN:     return "IMIN";
        case NODE_STD:      return "STD";
        case NODE_MEDIAN:   return "MEDIAN";
        case NODE_PERC:     return "PERC";
    }
    return "UNKNOWN";
}

static const char *prog_sym_name(const calc_program_t *prog, int slot, int is_scalar) {
    if (is_scalar) {
        if (slot >= 0 && slot < prog->n_scalar_syms) return prog->scalar_syms[slot].name;
    } else {
        if (slot >= 0 && slot < prog->n_vector_syms) return prog->vector_syms[slot].name;
    }
    return "?";
}

static void dump_node(const calc_program_t *prog, const calc_node_t *n,
                      int indent, calc_strbuf_t *sb) {
    int i;
    size_t k;
    if (!n || sb->oom) return;
    for (i = 0; i < indent; i++) sb_appendf(sb, "  ");
    sb_appendf(sb, "%s[%s]", node_kind_name(n->kind), n->is_scalar ? "s" : "v");
    switch (n->kind) {
        case NODE_REAL:
            sb_appendf(sb, " %.17g\n", n->real_val);
            break;
        case NODE_IDENT:
            sb_appendf(sb, " %s (slot %d)\n",
                       prog_sym_name(prog, n->sym_slot, n->sym_is_scalar),
                       n->sym_slot);
            break;
        case NODE_ASSIGN:
        case NODE_FOR:
        case NODE_GEN:
            sb_appendf(sb, " %s (slot %d)\n",
                       prog_sym_name(prog, n->sym_slot, n->sym_is_scalar),
                       n->sym_slot);
            break;
        case NODE_RANGE:
            sb_appendf(sb, " %c:%c\n",
                       (n->flags & CALC_RANGE_EXACT_LOWER) ? '[' : '(',
                       (n->flags & CALC_RANGE_EXACT_UPPER) ? ']' : ')');
            break;
        case NODE_RAND:
        case NODE_RANDN:
            sb_appendf(sb, " (id %d)\n", n->rand_id);
            break;
        default:
            sb_appendf(sb, "\n");
            break;
    }

    if (n->kind == NODE_LET) {
        for (k = 0; k < n->n_bindings; k++) {
            for (i = 0; i < indent + 1; i++) sb_appendf(sb, "  ");
            sb_appendf(sb, "BIND %s (slot %d):\n",
                       prog_sym_name(prog, n->bindings[k].sym_slot,
                                     n->bindings[k].sym_is_scalar),
                       n->bindings[k].sym_slot);
            dump_node(prog, n->bindings[k].expr, indent + 2, sb);
        }
        dump_node(prog, n->child[0], indent + 1, sb);
        return;
    }
    if (n->kind == NODE_EXPRLIST || n->kind == NODE_VEC) {
        for (k = 0; k < n->n_items; k++) {
            dump_node(prog, n->items[k], indent + 1, sb);
        }
        return;
    }
    for (i = 0; i < n->n_fixed; i++) {
        dump_node(prog, n->child[i], indent + 1, sb);
    }
}

char *calc_program_dump(const calc_program_t *prog) {
    calc_strbuf_t sb;
    if (!prog || !prog->root) return NULL;
    memset(&sb, 0, sizeof(sb));
    sb_appendf(&sb, "calc_program(n_inputs=%d, result=%s, scalar_syms=%d, vector_syms=%d)\n",
               prog->n_inputs, prog->root->is_scalar ? "scalar" : "vector",
               prog->n_scalar_syms, prog->n_vector_syms);
    dump_node(prog, prog->root, 1, &sb);
    if (sb.oom) {
        free(sb.data);
        return NULL;
    }
    return sb.data;
}

/* =========================================================================
 * Reentrant Strict-FP Chunk Evaluator
 * ========================================================================= */

typedef struct {
    int initialized;
    int is_ext;
    const double *const *ext_ptrs;
    double **el;
    size_t len;
    size_t cap;
} calc_vec_slot_t;

typedef struct {
    double **el;
    size_t len;
    size_t cap;
    const double *const *ext; /* Non-NULL if zero-copy immutable view (e.g. A). */
} calc_vec_val_t;

struct calc_ctx {
    const calc_program_t *prog;
    size_t max_width;
    calc_eval_opts_t opts;

    /* Preallocated per-symbol scalar storage: n_scalar_syms * max_width doubles. */
    double *scalar_slots;

    /* Per-symbol vector storage: n_vector_syms entries. */
    calc_vec_slot_t *vec_slots;

    /* Reusable temporary scalar buffer pool (each buffer has max_width doubles). */
    double **buf_pool;
    size_t buf_pool_len;
    size_t buf_pool_cap;

    /* Reusable temporary mask buffer pool (each buffer has max_width bytes). */
    uint8_t **mask_pool;
    size_t mask_pool_len;
    size_t mask_pool_cap;

    /* Starting global voxel index for counter-based PRNG invariance. */
    uint64_t voxel_offset;

    /* Per-node, per-lane PRNG invocation counters: n_rand_nodes * max_width. */
    uint64_t *rand_inv;

    /* Reusable per-thread scratch buffer for median()/perc() sorting (no qsort). */
    double *sort_scratch;
    size_t sort_scratch_cap;

    /* Per-eval error state (no globals). */
    calc_status_t status;
    char *errbuf;
    size_t errbuf_len;
};

static void ctx_set_err(calc_ctx_t *ctx, calc_status_t st, int line, int col,
                        const char *fmt, ...) {
    va_list ap;
    char msg[384];
    if (ctx->status != CALC_OK) return;
    ctx->status = st;
    if (!ctx->errbuf || ctx->errbuf_len == 0) return;
    va_start(ap, fmt);
    (void)vsnprintf(msg, sizeof(msg), fmt, ap);
    va_end(ap);
    msg[sizeof(msg) - 1] = '\0';
    if (line > 0) {
        calc_write_err(ctx->errbuf, ctx->errbuf_len, "line %d, col %d: %s",
                       line, col, msg);
    } else {
        calc_write_err(ctx->errbuf, ctx->errbuf_len, "%s", msg);
    }
}

static double *ctx_buf_acquire(calc_ctx_t *ctx) {
    double *buf = NULL;
    if (ctx->buf_pool_len > 0) {
        return ctx->buf_pool[--ctx->buf_pool_len];
    }
    buf = (double *)malloc(ctx->max_width * sizeof(double));
    if (!buf) {
        ctx_set_err(ctx, CALC_ERR_NOMEM, 0, 0, "out of memory allocating eval buffer");
        return NULL;
    }
    return buf;
}

static void ctx_buf_release(calc_ctx_t *ctx, double *buf) {
    if (!buf) return;
    if (ctx->buf_pool_len == ctx->buf_pool_cap) {
        size_t new_cap = (ctx->buf_pool_cap == 0) ? 16 : ctx->buf_pool_cap * 2;
        size_t bytes = 0;
        double **tmp = NULL;
        if (!calc_mul_size(new_cap, sizeof(*tmp), &bytes)) {
            free(buf);
            return;
        }
        tmp = (double **)realloc(ctx->buf_pool, bytes);
        if (!tmp) {
            free(buf);
            return;
        }
        ctx->buf_pool = tmp;
        ctx->buf_pool_cap = new_cap;
    }
    ctx->buf_pool[ctx->buf_pool_len++] = buf;
}

static uint8_t *ctx_mask_acquire(calc_ctx_t *ctx) {
    uint8_t *m = NULL;
    if (ctx->mask_pool_len > 0) {
        return ctx->mask_pool[--ctx->mask_pool_len];
    }
    m = (uint8_t *)malloc(ctx->max_width * sizeof(uint8_t));
    if (!m) {
        ctx_set_err(ctx, CALC_ERR_NOMEM, 0, 0, "out of memory allocating mask buffer");
        return NULL;
    }
    return m;
}

static void ctx_mask_release(calc_ctx_t *ctx, uint8_t *m) {
    if (!m) return;
    if (ctx->mask_pool_len == ctx->mask_pool_cap) {
        size_t new_cap = (ctx->mask_pool_cap == 0) ? 16 : ctx->mask_pool_cap * 2;
        size_t bytes = 0;
        uint8_t **tmp = NULL;
        if (!calc_mul_size(new_cap, sizeof(*tmp), &bytes)) {
            free(m);
            return;
        }
        tmp = (uint8_t **)realloc(ctx->mask_pool, bytes);
        if (!tmp) {
            free(m);
            return;
        }
        ctx->mask_pool = tmp;
        ctx->mask_pool_cap = new_cap;
    }
    ctx->mask_pool[ctx->mask_pool_len++] = m;
}

static void vec_val_release(calc_ctx_t *ctx, calc_vec_val_t *v) {
    size_t k;
    if (!v) return;
    if (!v->ext && v->el) {
        for (k = 0; k < v->len; k++) {
            ctx_buf_release(ctx, v->el[k]);
        }
        free(v->el);
    }
    v->el = NULL;
    v->ext = NULL;
    v->len = 0;
    v->cap = 0;
}

static int vec_val_push(calc_ctx_t *ctx, calc_vec_val_t *v, double *buf) {
    if (v->len == v->cap) {
        size_t new_cap = (v->cap == 0) ? 8 : v->cap * 2;
        size_t bytes = 0;
        double **tmp = NULL;
        if (!calc_mul_size(new_cap, sizeof(*tmp), &bytes)) {
            ctx_set_err(ctx, CALC_ERR_NOMEM, 0, 0, "vector allocation overflow");
            return 0;
        }
        tmp = (double **)realloc(v->el, bytes);
        if (!tmp) {
            ctx_set_err(ctx, CALC_ERR_NOMEM, 0, 0, "out of memory growing vector");
            return 0;
        }
        v->el = tmp;
        v->cap = new_cap;
    }
    v->el[v->len++] = buf;
    return 1;
}

static const double *vec_val_elem(const calc_vec_val_t *v, size_t k) {
    return v->ext ? v->ext[k] : v->el[k];
}

static int vec_slot_ensure_cap(calc_ctx_t *ctx, calc_vec_slot_t *slot, size_t need) {
    size_t k;
    if (need <= slot->cap) return 1;
    {
        size_t bytes = 0;
        double **tmp = NULL;
        if (!calc_mul_size(need, sizeof(*tmp), &bytes)) {
            ctx_set_err(ctx, CALC_ERR_NOMEM, 0, 0, "vector slot allocation overflow");
            return 0;
        }
        tmp = (double **)realloc(slot->el, bytes);
        if (!tmp) {
            ctx_set_err(ctx, CALC_ERR_NOMEM, 0, 0, "out of memory allocating vector slot");
            return 0;
        }
        slot->el = tmp;
    }
    for (k = slot->cap; k < need; k++) {
        slot->el[k] = (double *)malloc(ctx->max_width * sizeof(double));
        if (!slot->el[k]) {
            size_t j;
            for (j = slot->cap; j < k; j++) {
                free(slot->el[j]);
                slot->el[j] = NULL;
            }
            ctx_set_err(ctx, CALC_ERR_NOMEM, 0, 0, "out of memory allocating vector slot element");
            return 0;
        }
    }
    slot->cap = need;
    return 1;
}

calc_ctx_t *calc_ctx_create(const calc_program_t *prog, size_t max_width,
                            const calc_eval_opts_t *opts) {
    calc_ctx_t *ctx = NULL;
    size_t total_scalars = 0;
    size_t bytes = 0;

    if (!prog || max_width == 0 || max_width > CALC_MAX_EVAL_WIDTH) {
        return NULL;
    }

    ctx = (calc_ctx_t *)calloc(1, sizeof(*ctx));
    if (!ctx) return NULL;
    ctx->prog = prog;
    ctx->max_width = max_width;
    if (opts) {
        ctx->opts = *opts;
    } else {
        calc_eval_opts_init(&ctx->opts);
    }

    if (prog->n_scalar_syms > 0) {
        if (!calc_mul_size((size_t)prog->n_scalar_syms, max_width, &total_scalars) ||
            !calc_mul_size(total_scalars, sizeof(double), &bytes)) {
            goto fail;
        }
        ctx->scalar_slots = (double *)malloc(bytes);
        if (!ctx->scalar_slots) goto fail;
    }

    if (prog->n_vector_syms > 0) {
        ctx->vec_slots = (calc_vec_slot_t *)calloc((size_t)prog->n_vector_syms,
                                                   sizeof(calc_vec_slot_t));
        if (!ctx->vec_slots) goto fail;
    }

    if (prog->n_rand_nodes > 0) {
        size_t total_rand = 0;
        if (!calc_mul_size((size_t)prog->n_rand_nodes, max_width, &total_rand) ||
            !calc_mul_size(total_rand, sizeof(uint64_t), &bytes)) {
            goto fail;
        }
        ctx->rand_inv = (uint64_t *)calloc(total_rand, sizeof(uint64_t));
        if (!ctx->rand_inv) goto fail;
    }

    return ctx;

fail:
    calc_ctx_free(ctx);
    return NULL;
}

void calc_ctx_set_voxel_offset(calc_ctx_t *ctx, uint64_t voxel_offset) {
    if (!ctx) return;
    ctx->voxel_offset = voxel_offset;
}

void calc_ctx_free(calc_ctx_t *ctx) {
    size_t i;
    int s;
    if (!ctx) return;

    free(ctx->scalar_slots);
    free(ctx->rand_inv);
    free(ctx->sort_scratch);

    if (ctx->vec_slots && ctx->prog) {
        for (s = 0; s < ctx->prog->n_vector_syms; s++) {
            for (i = 0; i < ctx->vec_slots[s].cap; i++) {
                free(ctx->vec_slots[s].el[i]);
            }
            free(ctx->vec_slots[s].el);
        }
        free(ctx->vec_slots);
    }

    for (i = 0; i < ctx->buf_pool_len; i++) {
        free(ctx->buf_pool[i]);
    }
    free(ctx->buf_pool);

    for (i = 0; i < ctx->mask_pool_len; i++) {
        free(ctx->mask_pool[i]);
    }
    free(ctx->mask_pool);

    free(ctx);
}

static void sym_write_scalar(calc_ctx_t *ctx, int slot, size_t width,
                             const uint8_t *mask, const double *src) {
    double *dst = &ctx->scalar_slots[(size_t)slot * ctx->max_width];
    size_t i;
    if (!mask) {
        memcpy(dst, src, width * sizeof(double));
    } else {
        for (i = 0; i < width; i++) {
            if (mask[i]) dst[i] = src[i];
        }
    }
}

static int sym_write_vector(calc_ctx_t *ctx, int slot_idx, size_t width,
                            const uint8_t *mask, const calc_vec_val_t *v,
                            int line, int col) {
    calc_vec_slot_t *slot = &ctx->vec_slots[slot_idx];
    size_t k, i;
    double nan_val = calc_expr_nan();

    if (slot->initialized && slot->is_ext) {
        /* Copy external vector into owned storage before partial modification. */
        size_t old_len = slot->len;
        const double *const *old_ext = slot->ext_ptrs;
        if (mask && old_len != v->len) {
            ctx_set_err(ctx, CALC_ERR_RUNTIME, line, col,
                        "assigned vector length (%lu) does not match '%s' length (%lu) in conditional branch",
                        (unsigned long)v->len,
                        prog_sym_name(ctx->prog, slot_idx, 0),
                        (unsigned long)old_len);
            return 0;
        }
        if (!vec_slot_ensure_cap(ctx, slot, v->len)) return 0;
        if (mask) {
            for (k = 0; k < old_len; k++) {
                memcpy(slot->el[k], old_ext[k], width * sizeof(double));
            }
        }
        slot->is_ext = 0;
        slot->ext_ptrs = NULL;
    }

    if (!slot->initialized || slot->len != v->len) {
        if (slot->initialized && mask && slot->len != v->len) {
            ctx_set_err(ctx, CALC_ERR_RUNTIME, line, col,
                        "assigned vector length (%lu) does not match '%s' length (%lu) in conditional branch",
                        (unsigned long)v->len,
                        prog_sym_name(ctx->prog, slot_idx, 0),
                        (unsigned long)slot->len);
            return 0;
        }
        if (!vec_slot_ensure_cap(ctx, slot, v->len)) return 0;
        slot->len = v->len;
        slot->initialized = 1;
        slot->is_ext = 0;
        slot->ext_ptrs = NULL;
        if (mask) {
            for (k = 0; k < v->len; k++) {
                for (i = 0; i < width; i++) {
                    slot->el[k][i] = nan_val;
                }
            }
        }
    }

    for (k = 0; k < v->len; k++) {
        const double *src = vec_val_elem(v, k);
        if (!mask) {
            memcpy(slot->el[k], src, width * sizeof(double));
        } else {
            for (i = 0; i < width; i++) {
                if (mask[i]) slot->el[k][i] = src[i];
            }
        }
    }
    return 1;
}

static double *eval_scalar(calc_ctx_t *ctx, size_t width,
                           const uint8_t *mask, const calc_node_t *n);
static int eval_vector(calc_ctx_t *ctx, size_t width,
                       const uint8_t *mask, const calc_node_t *n,
                       calc_vec_val_t *out);

static double eval_pow_strict(double a, double b, double illegal) {
    double r;
    if (a == 0.0 && b < 0.0) return illegal;
    if (a < 0.0 && (!calc_expr_isfinite(b) || floor(b) != b)) return illegal;
    r = pow(a, b);
    if (calc_expr_isnan(r)) return illegal;
    return r;
}

/* Clean-room BSD-2-Clause normal upper tail Q(z) = P(Z > z) = 0.5*erfc(z/sqrt(2))
 * and its inverse Q^{-1}(p), using the Hastings (1955) / Abramowitz-Stegun 26.2.23
 * rational initial estimate refined by Newton-Raphson iterations on erfc(). */
static double calc_qg(double z) {
    static const double kInvSqrt2 = 0.707106781186547524400844362104849039;
    return 0.5 * erfc(z * kInvSqrt2);
}

static double calc_qginv(double p) {
    static const double kInvSqrt2Pi = 0.398942280401432677939946059934381868;
    static const double kMaxZ = 13.0;
    static const double kTailCutoff = 6.1172e-39; /* Q(13.0) ~= 6.1171644e-39 */
    double tail;
    double sign;
    double t, num, den, z;
    int iter;

    if (p == 0.5) return 0.0;
    if (p < 0.5) {
        tail = p;
        sign = 1.0;
    } else {
        tail = 1.0 - p;
        sign = -1.0;
    }

    if (tail <= kTailCutoff) {
        return sign * kMaxZ;
    }

    t = sqrt(-2.0 * log(tail));
    num = (0.010328 * t + 0.802853) * t + 2.515517;
    den = ((0.001308 * t + 0.189269) * t + 1.432788) * t + 1.0;
    z = t - num / den;

    for (iter = 0; iter < 4; iter++) {
        double err = calc_qg(z) - tail;
        double pdf = kInvSqrt2Pi * exp(-0.5 * z * z);
        if (pdf == 0.0) break;
        z += err / pdf;
    }

    if (z > kMaxZ) z = kMaxZ;
    if (z < 0.0) z = 0.0;
    return sign * z;
}

/* Deterministic counter-based SplitMix64 mixer (Stafford Mix13). */
static uint64_t calc_splitmix64_mix(uint64_t z) {
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static uint64_t calc_prng_state(uint64_t seed, uint64_t voxel_idx,
                                uint64_t node_id, uint64_t inv) {
    uint64_t s = calc_splitmix64_mix(seed + 0x9e3779b97f4a7c15ULL);
    s = calc_splitmix64_mix(s ^ (voxel_idx + 0x9e3779b97f4a7c15ULL));
    s = calc_splitmix64_mix(s ^ (node_id + 0xbf58476d1ce4e5b9ULL));
    s = calc_splitmix64_mix(s ^ (inv + 0x94d049bb133111ebULL));
    return s;
}

/* In-place sorting on per-thread scratch (insertion sort + heapsort; no qsort).
 * Caller guarantees no NaN elements are present in a[0..n-1]. */
static double *ctx_sort_scratch_ensure(calc_ctx_t *ctx, size_t need) {
    size_t new_cap;
    size_t bytes = 0;
    double *tmp = NULL;
    if (need <= ctx->sort_scratch_cap) {
        return ctx->sort_scratch;
    }
    new_cap = (ctx->sort_scratch_cap == 0) ? 64 : ctx->sort_scratch_cap;
    while (new_cap < need) {
        if (new_cap > ((size_t)-1) / 2) {
            new_cap = need;
            break;
        }
        new_cap *= 2;
    }
    if (!calc_mul_size(new_cap, sizeof(double), &bytes)) {
        ctx_set_err(ctx, CALC_ERR_NOMEM, 0, 0, "sort scratch allocation overflow");
        return NULL;
    }
    tmp = (double *)realloc(ctx->sort_scratch, bytes);
    if (!tmp) {
        ctx_set_err(ctx, CALC_ERR_NOMEM, 0, 0, "out of memory allocating sort scratch");
        return NULL;
    }
    ctx->sort_scratch = tmp;
    ctx->sort_scratch_cap = new_cap;
    return ctx->sort_scratch;
}

static void calc_sift_down(double *a, size_t root, size_t end) {
    if (end == 0) return;
    while (root <= (end - 1) / 2) {
        size_t child = root * 2 + 1;
        size_t swap_idx = root;
        if (a[swap_idx] < a[child]) {
            swap_idx = child;
        }
        if (child + 1 <= end && a[swap_idx] < a[child + 1]) {
            swap_idx = child + 1;
        }
        if (swap_idx == root) return;
        {
            double tmp = a[root];
            a[root] = a[swap_idx];
            a[swap_idx] = tmp;
        }
        root = swap_idx;
    }
}

static void calc_sort_doubles(double *a, size_t n) {
    size_t i;
    if (n <= 1) return;
    if (n <= 24) {
        for (i = 1; i < n; i++) {
            double key = a[i];
            size_t j = i;
            while (j > 0 && a[j - 1] > key) {
                a[j] = a[j - 1];
                j--;
            }
            a[j] = key;
        }
        return;
    }
    i = n / 2;
    while (i > 0) {
        i--;
        calc_sift_down(a, i, n - 1);
    }
    i = n - 1;
    while (i > 0) {
        double tmp = a[0];
        a[0] = a[i];
        a[i] = tmp;
        i--;
        calc_sift_down(a, 0, i);
    }
}

static double calc_midpoint_safe(double lo, double hi) {
    if (lo == hi) return lo;
    if (calc_expr_isfinite(lo) && calc_expr_isfinite(hi)) {
        double s = lo + hi;
        return calc_expr_isfinite(s) ? (0.5 * s) : (0.5 * lo + 0.5 * hi);
    }
    return 0.5 * lo + 0.5 * hi;
}

static double *eval_scalar(calc_ctx_t *ctx, size_t width,
                           const uint8_t *mask, const calc_node_t *n) {
    double nan_val = calc_expr_nan();
    double illegal = ctx->opts.illegal_value;
    size_t i, k;

    if (ctx->status != CALC_OK) return NULL;

    switch (n->kind) {
        case NODE_REAL: {
            double *out = ctx_buf_acquire(ctx);
            if (!out) return NULL;
            for (i = 0; i < width; i++) {
                out[i] = (!mask || mask[i]) ? n->real_val : nan_val;
            }
            return out;
        }

        case NODE_NAN: {
            double *out = ctx_buf_acquire(ctx);
            if (!out) return NULL;
            for (i = 0; i < width; i++) out[i] = nan_val;
            return out;
        }

        case NODE_RAND:
        case NODE_RANDN: {
            static const double kInv2Pow53 = 1.0 / 9007199254740992.0;
            static const double kTwoPi = 6.283185307179586476925286766559005768;
            double *out = ctx_buf_acquire(ctx);
            uint64_t *inv_row;
            uint64_t seed = ctx->opts.rand_seed;
            uint64_t node_id = (uint64_t)n->rand_id;
            if (!out) return NULL;
            inv_row = &ctx->rand_inv[(size_t)n->rand_id * ctx->max_width];
            for (i = 0; i < width; i++) {
                uint64_t inv, state;
                if (mask && !mask[i]) {
                    out[i] = nan_val;
                    continue;
                }
                inv = inv_row[i]++;
                state = calc_prng_state(seed, ctx->voxel_offset + (uint64_t)i,
                                        node_id, inv);
                if (n->kind == NODE_RAND) {
                    uint64_t u = calc_splitmix64_mix(state + 0x9e3779b97f4a7c15ULL);
                    out[i] = (double)(u >> 11) * kInv2Pow53;
                } else {
                    uint64_t u1_raw = calc_splitmix64_mix(state + 0x9e3779b97f4a7c15ULL);
                    uint64_t u2_raw = calc_splitmix64_mix(state + 0x3c6ef372fe94f82aULL);
                    double u1 = ((double)(u1_raw >> 11) + 0.5) * kInv2Pow53;
                    double u2 = (double)(u2_raw >> 11) * kInv2Pow53;
                    if (u1 >= 1.0) u1 = 1.0 - kInv2Pow53;
                    out[i] = sqrt(-2.0 * log(u1)) * cos(kTwoPi * u2);
                }
            }
            return out;
        }

        case NODE_IDENT: {
            const double *src = &ctx->scalar_slots[(size_t)n->sym_slot * ctx->max_width];
            double *out = ctx_buf_acquire(ctx);
            if (!out) return NULL;
            if (!mask) {
                memcpy(out, src, width * sizeof(double));
            } else {
                for (i = 0; i < width; i++) {
                    out[i] = mask[i] ? src[i] : nan_val;
                }
            }
            return out;
        }

        case NODE_EXPRLIST: {
            for (k = 0; k + 1 < n->n_items; k++) {
                const calc_node_t *item = n->items[k];
                if (item->is_scalar) {
                    double *tmp = eval_scalar(ctx, width, mask, item);
                    ctx_buf_release(ctx, tmp);
                } else {
                    calc_vec_val_t vtmp;
                    memset(&vtmp, 0, sizeof(vtmp));
                    (void)eval_vector(ctx, width, mask, item, &vtmp);
                    vec_val_release(ctx, &vtmp);
                }
                if (ctx->status != CALC_OK) return NULL;
            }
            return eval_scalar(ctx, width, mask, n->items[n->n_items - 1]);
        }

        case NODE_ASSIGN: {
            double *rhs = eval_scalar(ctx, width, mask, n->child[0]);
            if (!rhs || ctx->status != CALC_OK) {
                ctx_buf_release(ctx, rhs);
                return NULL;
            }
            sym_write_scalar(ctx, n->sym_slot, width, mask, rhs);
            return rhs;
        }

        case NODE_LET: {
            for (k = 0; k < n->n_bindings; k++) {
                const calc_let_bind_t *b = &n->bindings[k];
                if (b->sym_is_scalar) {
                    double *val = eval_scalar(ctx, width, mask, b->expr);
                    if (!val || ctx->status != CALC_OK) {
                        ctx_buf_release(ctx, val);
                        return NULL;
                    }
                    sym_write_scalar(ctx, b->sym_slot, width, mask, val);
                    ctx_buf_release(ctx, val);
                } else {
                    calc_vec_val_t vval;
                    memset(&vval, 0, sizeof(vval));
                    if (!eval_vector(ctx, width, mask, b->expr, &vval)) {
                        vec_val_release(ctx, &vval);
                        return NULL;
                    }
                    if (!sym_write_vector(ctx, b->sym_slot, width, mask, &vval,
                                          n->line, n->col)) {
                        vec_val_release(ctx, &vval);
                        return NULL;
                    }
                    vec_val_release(ctx, &vval);
                }
            }
            return eval_scalar(ctx, width, mask, n->child[0]);
        }

        case NODE_FOR: {
            calc_vec_val_t els;
            double *out = NULL;
            memset(&els, 0, sizeof(els));
            if (!eval_vector(ctx, width, mask, n->child[0], &els)) {
                vec_val_release(ctx, &els);
                return NULL;
            }
            for (k = 0; k < els.len; k++) {
                sym_write_scalar(ctx, n->sym_slot, width, mask, vec_val_elem(&els, k));
                if (n->child[1]->is_scalar) {
                    double *tmp = eval_scalar(ctx, width, mask, n->child[1]);
                    ctx_buf_release(ctx, tmp);
                } else {
                    calc_vec_val_t vtmp;
                    memset(&vtmp, 0, sizeof(vtmp));
                    (void)eval_vector(ctx, width, mask, n->child[1], &vtmp);
                    vec_val_release(ctx, &vtmp);
                }
                if (ctx->status != CALC_OK) {
                    vec_val_release(ctx, &els);
                    return NULL;
                }
            }
            out = ctx_buf_acquire(ctx);
            if (!out) {
                vec_val_release(ctx, &els);
                return NULL;
            }
            for (i = 0; i < width; i++) {
                out[i] = (!mask || mask[i]) ? (double)els.len : nan_val;
            }
            vec_val_release(ctx, &els);
            return out;
        }

        case NODE_IFELSE: {
            double *cond = NULL;
            double *s_then = NULL;
            double *s_else = NULL;
            double *out = NULL;
            uint8_t *then_mask = NULL;
            uint8_t *else_mask = NULL;
            uint8_t *isnan_mask = NULL;
            int any_then = 0, any_else = 0;
            int all_then = 1, all_else = 1;
            int has_else = (n->n_fixed > 2);

            cond = eval_scalar(ctx, width, mask, n->child[0]);
            if (!cond || ctx->status != CALC_OK) goto ifelse_s_cleanup;

            then_mask = ctx_mask_acquire(ctx);
            else_mask = ctx_mask_acquire(ctx);
            isnan_mask = ctx_mask_acquire(ctx);
            if (!then_mask || !else_mask || !isnan_mask) goto ifelse_s_cleanup;

            for (i = 0; i < width; i++) {
                int active = (!mask || mask[i] != 0);
                if (!active) {
                    then_mask[i] = 0;
                    else_mask[i] = 0;
                    isnan_mask[i] = 0;
                    all_then = 0;
                    all_else = 0;
                } else if (calc_expr_isnan(cond[i])) {
                    then_mask[i] = 0;
                    else_mask[i] = 0;
                    isnan_mask[i] = 1;
                    all_then = 0;
                    all_else = 0;
                } else if (cond[i] != 0.0) {
                    then_mask[i] = 1;
                    else_mask[i] = 0;
                    isnan_mask[i] = 0;
                    any_then = 1;
                    all_else = 0;
                } else {
                    then_mask[i] = 0;
                    else_mask[i] = 1;
                    isnan_mask[i] = 0;
                    any_else = 1;
                    all_then = 0;
                }
            }
            ctx_buf_release(ctx, cond);
            cond = NULL;

            if (any_then) {
                s_then = eval_scalar(ctx, width, all_then ? NULL : then_mask, n->child[1]);
                if (!s_then || ctx->status != CALC_OK) goto ifelse_s_cleanup;
            }
            if (any_else && has_else) {
                s_else = eval_scalar(ctx, width, all_else ? NULL : else_mask, n->child[2]);
                if (!s_else || ctx->status != CALC_OK) goto ifelse_s_cleanup;
            }

            if (s_then) {
                out = s_then;
                s_then = NULL;
                for (i = 0; i < width; i++) {
                    if (mask && !mask[i]) {
                        out[i] = nan_val;
                    } else if (isnan_mask[i]) {
                        out[i] = illegal;
                    } else if (else_mask[i]) {
                        out[i] = has_else ? s_else[i] : 0.0;
                    }
                }
            } else if (s_else) {
                out = s_else;
                s_else = NULL;
                for (i = 0; i < width; i++) {
                    if (mask && !mask[i]) {
                        out[i] = nan_val;
                    } else if (isnan_mask[i]) {
                        out[i] = illegal;
                    }
                }
            } else {
                out = ctx_buf_acquire(ctx);
                if (!out) goto ifelse_s_cleanup;
                for (i = 0; i < width; i++) {
                    if (mask && !mask[i]) {
                        out[i] = nan_val;
                    } else if (isnan_mask[i]) {
                        out[i] = illegal;
                    } else {
                        out[i] = 0.0;
                    }
                }
            }

        ifelse_s_cleanup:
            ctx_buf_release(ctx, cond);
            ctx_buf_release(ctx, s_then);
            ctx_buf_release(ctx, s_else);
            ctx_mask_release(ctx, then_mask);
            ctx_mask_release(ctx, else_mask);
            ctx_mask_release(ctx, isnan_mask);
            if (ctx->status != CALC_OK) {
                ctx_buf_release(ctx, out);
                return NULL;
            }
            return out;
        }

        case NODE_INDEX: {
            calc_vec_val_t v;
            double *idx_buf = NULL;
            double *out = NULL;
            memset(&v, 0, sizeof(v));

            if (!eval_vector(ctx, width, mask, n->child[0], &v)) goto idx_cleanup;
            idx_buf = eval_scalar(ctx, width, mask, n->child[1]);
            if (!idx_buf || ctx->status != CALC_OK) goto idx_cleanup;

            out = idx_buf;
            idx_buf = NULL;

            for (i = 0; i < width; i++) {
                double raw, r;
                size_t idx;
                if (mask && !mask[i]) {
                    out[i] = nan_val;
                    continue;
                }
                raw = out[i];
                if (!calc_expr_isfinite(raw)) {
                    ctx_set_err(ctx, CALC_ERR_BOUNDS, n->line, n->col,
                                "vector index is NaN or infinite");
                    goto idx_cleanup;
                }
                r = floor(raw + 0.5);
                if (r < 0.0 || r >= (double)v.len) {
                    ctx_set_err(ctx, CALC_ERR_BOUNDS, n->line, n->col,
                                "vector index %g out of bounds [0, %lu)",
                                r, (unsigned long)v.len);
                    goto idx_cleanup;
                }
                idx = (size_t)r;
                out[i] = vec_val_elem(&v, idx)[i];
            }

        idx_cleanup:
            vec_val_release(ctx, &v);
            ctx_buf_release(ctx, idx_buf);
            if (ctx->status != CALC_OK) {
                ctx_buf_release(ctx, out);
                return NULL;
            }
            return out;
        }

        case NODE_LEN: {
            calc_vec_val_t v;
            double *out = NULL;
            memset(&v, 0, sizeof(v));
            if (!eval_vector(ctx, width, mask, n->child[0], &v)) {
                vec_val_release(ctx, &v);
                return NULL;
            }
            out = ctx_buf_acquire(ctx);
            if (out) {
                for (i = 0; i < width; i++) {
                    out[i] = (!mask || mask[i]) ? (double)v.len : nan_val;
                }
            }
            vec_val_release(ctx, &v);
            return out;
        }

        case NODE_SUM:
        case NODE_PROD:
        case NODE_AVG: {
            calc_vec_val_t v;
            double *out = NULL;
            int prop_nan = ctx->opts.propagate_nan;
            memset(&v, 0, sizeof(v));

            if (!eval_vector(ctx, width, mask, n->child[0], &v)) {
                vec_val_release(ctx, &v);
                return NULL;
            }
            out = ctx_buf_acquire(ctx);
            if (!out) {
                vec_val_release(ctx, &v);
                return NULL;
            }
            for (i = 0; i < width; i++) {
                double acc = (n->kind == NODE_PROD) ? 1.0 : 0.0;
                size_t nvalid = 0;
                int has_nan = 0;
                if (mask && !mask[i]) {
                    out[i] = nan_val;
                    continue;
                }
                for (k = 0; k < v.len; k++) {
                    double val = vec_val_elem(&v, k)[i];
                    if (calc_expr_isnan(val)) {
                        has_nan = 1;
                    } else {
                        if (n->kind == NODE_PROD) acc *= val;
                        else acc += val;
                        nvalid++;
                    }
                }
                if ((has_nan && prop_nan) || nvalid == 0) {
                    out[i] = illegal;
                } else if (n->kind == NODE_AVG) {
                    out[i] = acc / (double)nvalid;
                } else {
                    out[i] = acc;
                }
            }
            vec_val_release(ctx, &v);
            return out;
        }

        case NODE_MAX:
        case NODE_MIN:
        case NODE_IMAX:
        case NODE_IMIN: {
            calc_vec_val_t v;
            double *out = NULL;
            int is_max = (n->kind == NODE_MAX || n->kind == NODE_IMAX);
            int want_idx = (n->kind == NODE_IMAX || n->kind == NODE_IMIN);
            memset(&v, 0, sizeof(v));

            if (!eval_vector(ctx, width, mask, n->child[0], &v)) {
                vec_val_release(ctx, &v);
                return NULL;
            }
            out = ctx_buf_acquire(ctx);
            if (!out) {
                vec_val_release(ctx, &v);
                return NULL;
            }
            for (i = 0; i < width; i++) {
                int found = 0;
                double best = 0.0;
                size_t best_idx = 0;
                if (mask && !mask[i]) {
                    out[i] = nan_val;
                    continue;
                }
                for (k = 0; k < v.len; k++) {
                    double val = vec_val_elem(&v, k)[i];
                    if (!calc_expr_isnan(val)) {
                        if (!found || (is_max ? (val > best) : (val < best))) {
                            best = val;
                            best_idx = k;
                            found = 1;
                        }
                    }
                }
                if (!found) {
                    out[i] = nan_val;
                } else {
                    out[i] = want_idx ? (double)best_idx : best;
                }
            }
            vec_val_release(ctx, &v);
            return out;
        }

        case NODE_STD: {
            calc_vec_val_t v;
            double *out = NULL;
            int prop_nan = ctx->opts.propagate_nan;
            memset(&v, 0, sizeof(v));

            if (!eval_vector(ctx, width, mask, n->child[0], &v)) {
                vec_val_release(ctx, &v);
                return NULL;
            }
            out = ctx_buf_acquire(ctx);
            if (!out) {
                vec_val_release(ctx, &v);
                return NULL;
            }
            for (i = 0; i < width; i++) {
                double sum = 0.0;
                double mean, sum_sq = 0.0;
                size_t nvalid = 0;
                int has_nan = 0;
                if (mask && !mask[i]) {
                    out[i] = nan_val;
                    continue;
                }
                for (k = 0; k < v.len; k++) {
                    double val = vec_val_elem(&v, k)[i];
                    if (calc_expr_isnan(val)) {
                        has_nan = 1;
                    } else {
                        sum += val;
                        nvalid++;
                    }
                }
                if ((has_nan && prop_nan) || nvalid < 2) {
                    out[i] = illegal;
                    continue;
                }
                mean = sum / (double)nvalid;
                for (k = 0; k < v.len; k++) {
                    double val = vec_val_elem(&v, k)[i];
                    if (!calc_expr_isnan(val)) {
                        double diff = val - mean;
                        sum_sq += diff * diff;
                    }
                }
                out[i] = sqrt(sum_sq / (double)(nvalid - 1));
            }
            vec_val_release(ctx, &v);
            return out;
        }

        case NODE_MEDIAN: {
            calc_vec_val_t v;
            double *out = NULL;
            double *scratch = NULL;
            int prop_nan = ctx->opts.propagate_nan;
            memset(&v, 0, sizeof(v));

            if (!eval_vector(ctx, width, mask, n->child[0], &v)) {
                vec_val_release(ctx, &v);
                return NULL;
            }
            if (v.len > 0) {
                scratch = ctx_sort_scratch_ensure(ctx, v.len);
                if (!scratch) {
                    vec_val_release(ctx, &v);
                    return NULL;
                }
            }
            out = ctx_buf_acquire(ctx);
            if (!out) {
                vec_val_release(ctx, &v);
                return NULL;
            }
            for (i = 0; i < width; i++) {
                size_t nvalid = 0;
                int has_nan = 0;
                if (mask && !mask[i]) {
                    out[i] = nan_val;
                    continue;
                }
                for (k = 0; k < v.len; k++) {
                    double val = vec_val_elem(&v, k)[i];
                    if (calc_expr_isnan(val)) {
                        has_nan = 1;
                    } else {
                        scratch[nvalid++] = val;
                    }
                }
                if ((has_nan && prop_nan) || nvalid == 0) {
                    out[i] = illegal;
                    continue;
                }
                calc_sort_doubles(scratch, nvalid);
                if (nvalid % 2 == 1) {
                    out[i] = scratch[nvalid / 2];
                } else {
                    out[i] = calc_midpoint_safe(scratch[nvalid / 2 - 1],
                                                scratch[nvalid / 2]);
                }
            }
            vec_val_release(ctx, &v);
            return out;
        }

        case NODE_PERC: {
            calc_vec_val_t v;
            double *p_buf = NULL;
            double *out = NULL;
            double *scratch = NULL;
            int prop_nan = ctx->opts.propagate_nan;
            memset(&v, 0, sizeof(v));

            if (!eval_vector(ctx, width, mask, n->child[0], &v)) goto perc_cleanup;
            p_buf = eval_scalar(ctx, width, mask, n->child[1]);
            if (!p_buf || ctx->status != CALC_OK) goto perc_cleanup;
            if (v.len > 0) {
                scratch = ctx_sort_scratch_ensure(ctx, v.len);
                if (!scratch) goto perc_cleanup;
            }

            out = p_buf;
            p_buf = NULL;

            for (i = 0; i < width; i++) {
                double pct;
                size_t nvalid = 0;
                int has_nan = 0;
                if (mask && !mask[i]) {
                    out[i] = nan_val;
                    continue;
                }
                pct = out[i];
                if (calc_expr_isnan(pct)) {
                    out[i] = nan_val;
                    continue;
                }
                if (pct < 0.0 || pct > 100.0) {
                    out[i] = illegal;
                    continue;
                }
                for (k = 0; k < v.len; k++) {
                    double val = vec_val_elem(&v, k)[i];
                    if (calc_expr_isnan(val)) {
                        has_nan = 1;
                    } else {
                        scratch[nvalid++] = val;
                    }
                }
                if ((has_nan && prop_nan) || nvalid == 0) {
                    out[i] = illegal;
                    continue;
                }
                if (nvalid == 1) {
                    out[i] = scratch[0];
                    continue;
                }
                calc_sort_doubles(scratch, nvalid);
                if (pct == 0.0) {
                    out[i] = scratch[0];
                } else if (pct == 100.0) {
                    out[i] = scratch[nvalid - 1];
                } else {
                    double idx = (pct / 100.0) * (double)(nvalid - 1);
                    size_t lo_i = (size_t)floor(idx);
                    if (lo_i >= nvalid - 1) {
                        out[i] = scratch[nvalid - 1];
                    } else {
                        size_t hi_i = lo_i + 1;
                        double frac = idx - (double)lo_i;
                        double a = scratch[lo_i];
                        double b = scratch[hi_i];
                        if (frac == 0.0 || a == b) {
                            out[i] = a;
                        } else if (frac == 0.5) {
                            out[i] = calc_midpoint_safe(a, b);
                        } else if (calc_expr_isfinite(a) && calc_expr_isfinite(b)) {
                            double diff = b - a;
                            out[i] = calc_expr_isfinite(diff)
                                ? (a + frac * diff)
                                : ((1.0 - frac) * a + frac * b);
                        } else {
                            out[i] = (1.0 - frac) * a + frac * b;
                        }
                    }
                }
            }

        perc_cleanup:
            vec_val_release(ctx, &v);
            ctx_buf_release(ctx, p_buf);
            if (ctx->status != CALC_OK) {
                ctx_buf_release(ctx, out);
                return NULL;
            }
            return out;
        }

        /* Unary scalar ops & math functions (1 scalar argument). */
        case NODE_NEG:
        case NODE_POS:
        case NODE_NOT:
        case NODE_ISNAN:
        case NODE_ISINF:
        case NODE_ISFINITE:
        case NODE_NAN_ZERO:
        case NODE_NANM:
        case NODE_ABS:
        case NODE_SQRT:
        case NODE_SQR:
        case NODE_RECIP:
        case NODE_BIN:
        case NODE_BINV:
        case NODE_EXP:
        case NODE_LOG:
        case NODE_LOG10:
        case NODE_SIN:
        case NODE_COS:
        case NODE_TAN:
        case NODE_ASIN:
        case NODE_ACOS:
        case NODE_ATAN:
        case NODE_SINH:
        case NODE_COSH:
        case NODE_TANH:
        case NODE_FLOOR:
        case NODE_CEIL:
        case NODE_ROUND:
        case NODE_TRUNC:
        case NODE_H2C:
        case NODE_C2H:
        case NODE_ZTOP:
        case NODE_ZTOPC:
        case NODE_PTOZ:
        case NODE_PTOZC: {
            double *a0 = eval_scalar(ctx, width, mask, n->child[0]);
            if (!a0 || ctx->status != CALC_OK) {
                ctx_buf_release(ctx, a0);
                return NULL;
            }
            for (i = 0; i < width; i++) {
                double x;
                if (mask && !mask[i]) {
                    a0[i] = nan_val;
                    continue;
                }
                x = a0[i];
                if (n->kind == NODE_ISNAN || n->kind == NODE_NANM) {
                    a0[i] = calc_expr_isnan(x) ? 1.0 : 0.0;
                    continue;
                }
                if (n->kind == NODE_NAN_ZERO) {
                    a0[i] = calc_expr_isnan(x) ? 0.0 : x;
                    continue;
                }
                if (n->kind == NODE_ISINF) {
                    a0[i] = calc_expr_isinf(x) ? 1.0 : 0.0;
                    continue;
                }
                if (n->kind == NODE_ISFINITE) {
                    a0[i] = calc_expr_isfinite(x) ? 1.0 : 0.0;
                    continue;
                }
                if (calc_expr_isnan(x)) {
                    a0[i] = nan_val;
                    continue;
                }
                switch (n->kind) {
                    case NODE_NEG:   a0[i] = -x; break;
                    case NODE_POS:   a0[i] = x; break;
                    case NODE_NOT:   a0[i] = (x == 0.0) ? 1.0 : 0.0; break;
                    case NODE_ABS:   a0[i] = fabs(x); break;
                    case NODE_SQRT:  a0[i] = (x < 0.0) ? illegal : sqrt(x); break;
                    case NODE_SQR:   a0[i] = x * x; break;
                    case NODE_RECIP: a0[i] = (x == 0.0) ? 0.0 : (1.0 / x); break;
                    case NODE_BIN:   a0[i] = (x > 0.0) ? 1.0 : 0.0; break;
                    case NODE_BINV:  a0[i] = (x > 0.0) ? 0.0 : 1.0; break;
                    case NODE_EXP:   a0[i] = exp(x); break;
                    case NODE_LOG:   a0[i] = (x <= 0.0) ? illegal : log(x); break;
                    case NODE_LOG10: a0[i] = (x <= 0.0) ? illegal : log10(x); break;
                    case NODE_SIN:   a0[i] = sin(x); break;
                    case NODE_COS:   a0[i] = cos(x); break;
                    case NODE_TAN:   a0[i] = tan(x); break;
                    case NODE_ASIN:  a0[i] = (x < -1.0 || x > 1.0) ? illegal : asin(x); break;
                    case NODE_ACOS:  a0[i] = (x < -1.0 || x > 1.0) ? illegal : acos(x); break;
                    case NODE_ATAN:  a0[i] = atan(x); break;
                    case NODE_SINH:  a0[i] = sinh(x); break;
                    case NODE_COSH:  a0[i] = cosh(x); break;
                    case NODE_TANH:  a0[i] = tanh(x); break;
                    case NODE_FLOOR: a0[i] = floor(x); break;
                    case NODE_CEIL:  a0[i] = ceil(x); break;
                    case NODE_ROUND: a0[i] = round(x); break;
                    case NODE_TRUNC: a0[i] = trunc(x); break;
                    case NODE_H2C: {
                        double v = (x > -1000.0 ? x : -1000.0) + 1000.0;
                        double boost = v - 900.0;
                        if (boost < 0.0) boost = 0.0;
                        else if (boost > 200.0) boost = 200.0;
                        a0[i] = v + boost * 9.0;
                        break;
                    }
                    case NODE_C2H: {
                        double boost = x - 900.0;
                        if (boost < 0.0) boost = 0.0;
                        else if (boost > 2000.0) boost = 2000.0;
                        a0[i] = (x - 1000.0) - boost * 0.9;
                        break;
                    }
                    case NODE_ZTOP:
                        if (x < -8.2923) a0[i] = 1.0;
                        else if (x > 8.2923) a0[i] = 0.0;
                        else a0[i] = calc_qg(x);
                        break;
                    case NODE_ZTOPC:
                        a0[i] = calc_qg(x < -8.29 ? -8.29 : x);
                        break;
                    case NODE_PTOZ:
                        a0[i] = (x <= 0.0 || x >= 1.0) ? 0.0 : calc_qginv(x);
                        break;
                    case NODE_PTOZC:
                        a0[i] = (x < 0.0 || x > 1.0) ? illegal : calc_qginv(x);
                        break;
                    default: break;
                }
            }
            return a0;
        }

        /* Binary scalar ops (2 scalar arguments, eager evaluation). */
        case NODE_ADD:
        case NODE_SUB:
        case NODE_MUL:
        case NODE_DIV:
        case NODE_POW:
        case NODE_MOD:
        case NODE_REM:
        case NODE_THR:
        case NODE_UTHR:
        case NODE_MAS:
        case NODE_ATAN2:
        case NODE_LT:
        case NODE_LE:
        case NODE_GT:
        case NODE_GE:
        case NODE_EQ:
        case NODE_NE:
        case NODE_AND:
        case NODE_OR: {
            double *a0 = NULL;
            double *a1 = NULL;
            a0 = eval_scalar(ctx, width, mask, n->child[0]);
            if (!a0 || ctx->status != CALC_OK) goto bin_cleanup;
            a1 = eval_scalar(ctx, width, mask, n->child[1]);
            if (!a1 || ctx->status != CALC_OK) goto bin_cleanup;

            for (i = 0; i < width; i++) {
                double x, y;
                if (mask && !mask[i]) {
                    a0[i] = nan_val;
                    continue;
                }
                x = a0[i];
                y = a1[i];
                if (calc_expr_isnan(x) || calc_expr_isnan(y)) {
                    a0[i] = nan_val;
                    continue;
                }
                switch (n->kind) {
                    case NODE_ADD:   a0[i] = x + y; break;
                    case NODE_SUB:   a0[i] = x - y; break;
                    case NODE_MUL:   a0[i] = x * y; break;
                    case NODE_DIV:   a0[i] = (y == 0.0) ? illegal : (x / y); break;
                    case NODE_POW:   a0[i] = eval_pow_strict(x, y, illegal); break;
                    case NODE_MOD:
                        if (y == 0.0 || !calc_expr_isfinite(x)) {
                            a0[i] = illegal;
                        } else {
                            double r = fmod(x, y);
                            a0[i] = calc_expr_isnan(r) ? illegal : r;
                        }
                        break;
                    case NODE_REM: {
                        double ty = trunc(y);
                        if (ty == 0.0 || !calc_expr_isfinite(x)) {
                            a0[i] = illegal;
                        } else {
                            double r = fmod(trunc(x), ty);
                            a0[i] = calc_expr_isnan(r) ? illegal : r;
                        }
                        break;
                    }
                    case NODE_THR:   a0[i] = (x < y) ? 0.0 : x; break;
                    case NODE_UTHR:  a0[i] = (x > y) ? 0.0 : x; break;
                    case NODE_MAS:   a0[i] = (y > 0.0) ? x : 0.0; break;
                    case NODE_ATAN2: a0[i] = atan2(x, y); break;
                    case NODE_LT:    a0[i] = (x < y) ? 1.0 : 0.0; break;
                    case NODE_LE:    a0[i] = (x <= y) ? 1.0 : 0.0; break;
                    case NODE_GT:    a0[i] = (x > y) ? 1.0 : 0.0; break;
                    case NODE_GE:    a0[i] = (x >= y) ? 1.0 : 0.0; break;
                    case NODE_EQ:    a0[i] = (x == y) ? 1.0 : 0.0; break;
                    case NODE_NE:    a0[i] = (x != y) ? 1.0 : 0.0; break;
                    case NODE_AND:   a0[i] = ((x != 0.0) && (y != 0.0)) ? 1.0 : 0.0; break;
                    case NODE_OR:    a0[i] = ((x != 0.0) || (y != 0.0)) ? 1.0 : 0.0; break;
                    default: break;
                }
            }

        bin_cleanup:
            ctx_buf_release(ctx, a1);
            if (ctx->status != CALC_OK) {
                ctx_buf_release(ctx, a0);
                return NULL;
            }
            return a0;
        }

        /* 3-arg scalar functions: clamp(v, lo, hi), segment(v, lo, hi). */
        case NODE_CLAMP:
        case NODE_SEGMENT: {
            double *a0 = NULL;
            double *a1 = NULL;
            double *a2 = NULL;
            a0 = eval_scalar(ctx, width, mask, n->child[0]);
            if (!a0 || ctx->status != CALC_OK) goto tri_cleanup;
            a1 = eval_scalar(ctx, width, mask, n->child[1]);
            if (!a1 || ctx->status != CALC_OK) goto tri_cleanup;
            a2 = eval_scalar(ctx, width, mask, n->child[2]);
            if (!a2 || ctx->status != CALC_OK) goto tri_cleanup;

            for (i = 0; i < width; i++) {
                double v, lo, hi;
                if (mask && !mask[i]) {
                    a0[i] = nan_val;
                    continue;
                }
                v = a0[i];
                lo = a1[i];
                hi = a2[i];
                if (calc_expr_isnan(v) || calc_expr_isnan(lo) || calc_expr_isnan(hi)) {
                    a0[i] = nan_val;
                    continue;
                }
                if (n->kind == NODE_CLAMP) {
                    if (v < lo) a0[i] = lo;
                    else if (v > hi) a0[i] = hi;
                    else a0[i] = v;
                } else {
                    a0[i] = (v >= lo && v <= hi) ? 1.0 : 0.0;
                }
            }

        tri_cleanup:
            ctx_buf_release(ctx, a1);
            ctx_buf_release(ctx, a2);
            if (ctx->status != CALC_OK) {
                ctx_buf_release(ctx, a0);
                return NULL;
            }
            return a0;
        }

        default:
            ctx_set_err(ctx, CALC_ERR_TYPE, n->line, n->col,
                        "internal error: non-scalar node in scalar evaluation");
            return NULL;
    }
}

static int infer_vector_len(const calc_ctx_t *ctx, size_t width,
                            const uint8_t *mask, const calc_node_t *n,
                            size_t *out_len, int depth);

/* Side-effect-free constant/chunk-uniform scalar inference for range bounds
 * inside unevaluated vector if/else branches. */
static int infer_const_scalar(const calc_ctx_t *ctx, size_t width,
                              const uint8_t *mask, const calc_node_t *n,
                              double *out_val, int depth) {
    double a = 0.0, b = 0.0;
    size_t vlen = 0;

    if (!n || depth > CALC_MAX_PARSE_DEPTH) return 0;

    switch (n->kind) {
        case NODE_REAL:
            if (!calc_expr_isfinite(n->real_val)) return 0;
            *out_val = n->real_val;
            return 1;

        case NODE_IDENT: {
            const double *src;
            size_t i;
            int found = 0;
            double v0 = 0.0;
            if (!n->sym_is_scalar || n->sym_slot < 0 ||
                n->sym_slot >= ctx->prog->n_scalar_syms) {
                return 0;
            }
            src = &ctx->scalar_slots[(size_t)n->sym_slot * ctx->max_width];
            for (i = 0; i < width; i++) {
                if (mask && !mask[i]) continue;
                if (!calc_expr_isfinite(src[i])) return 0;
                if (!found) {
                    v0 = src[i];
                    found = 1;
                } else if (src[i] != v0) {
                    return 0;
                }
            }
            if (!found) return 0;
            *out_val = v0;
            return 1;
        }

        case NODE_LEN:
            if (!infer_vector_len(ctx, width, mask, n->child[0], &vlen, depth + 1)) {
                return 0;
            }
            *out_val = (double)vlen;
            return 1;

        case NODE_NEG:
            if (!infer_const_scalar(ctx, width, mask, n->child[0], &a, depth + 1)) return 0;
            *out_val = -a;
            return calc_expr_isfinite(*out_val);

        case NODE_POS:
            return infer_const_scalar(ctx, width, mask, n->child[0], out_val, depth + 1);

        case NODE_ABS:
            if (!infer_const_scalar(ctx, width, mask, n->child[0], &a, depth + 1)) return 0;
            *out_val = fabs(a);
            return calc_expr_isfinite(*out_val);

        case NODE_FLOOR:
            if (!infer_const_scalar(ctx, width, mask, n->child[0], &a, depth + 1)) return 0;
            *out_val = floor(a);
            return calc_expr_isfinite(*out_val);

        case NODE_CEIL:
            if (!infer_const_scalar(ctx, width, mask, n->child[0], &a, depth + 1)) return 0;
            *out_val = ceil(a);
            return calc_expr_isfinite(*out_val);

        case NODE_ROUND:
            if (!infer_const_scalar(ctx, width, mask, n->child[0], &a, depth + 1)) return 0;
            *out_val = round(a);
            return calc_expr_isfinite(*out_val);

        case NODE_TRUNC:
            if (!infer_const_scalar(ctx, width, mask, n->child[0], &a, depth + 1)) return 0;
            *out_val = trunc(a);
            return calc_expr_isfinite(*out_val);

        case NODE_SQR:
            if (!infer_const_scalar(ctx, width, mask, n->child[0], &a, depth + 1)) return 0;
            *out_val = a * a;
            return calc_expr_isfinite(*out_val);

        case NODE_RECIP:
            if (!infer_const_scalar(ctx, width, mask, n->child[0], &a, depth + 1)) return 0;
            *out_val = (a == 0.0) ? 0.0 : (1.0 / a);
            return calc_expr_isfinite(*out_val);

        case NODE_BIN:
            if (!infer_const_scalar(ctx, width, mask, n->child[0], &a, depth + 1)) return 0;
            *out_val = (a > 0.0) ? 1.0 : 0.0;
            return 1;

        case NODE_BINV:
            if (!infer_const_scalar(ctx, width, mask, n->child[0], &a, depth + 1)) return 0;
            *out_val = (a > 0.0) ? 0.0 : 1.0;
            return 1;

        case NODE_ADD:
        case NODE_SUB:
        case NODE_MUL:
        case NODE_DIV:
        case NODE_REM:
        case NODE_THR:
        case NODE_UTHR:
        case NODE_MAS:
            if (!infer_const_scalar(ctx, width, mask, n->child[0], &a, depth + 1) ||
                !infer_const_scalar(ctx, width, mask, n->child[1], &b, depth + 1)) {
                return 0;
            }
            if (n->kind == NODE_ADD) *out_val = a + b;
            else if (n->kind == NODE_SUB) *out_val = a - b;
            else if (n->kind == NODE_MUL) *out_val = a * b;
            else if (n->kind == NODE_DIV) {
                if (b == 0.0) return 0;
                *out_val = a / b;
            } else if (n->kind == NODE_REM) {
                double ty = trunc(b);
                if (ty == 0.0) return 0;
                *out_val = fmod(trunc(a), ty);
            } else if (n->kind == NODE_THR) {
                *out_val = (a < b) ? 0.0 : a;
            } else if (n->kind == NODE_UTHR) {
                *out_val = (a > b) ? 0.0 : a;
            } else {
                *out_val = (b > 0.0) ? a : 0.0;
            }
            return calc_expr_isfinite(*out_val);

        default:
            return 0;
    }
}

/* Side-effect-free vector length inference used when a vector if/else chunk
 * executes neither branch (e.g., all-false omitted-else or all-NaN condition),
 * preserving eval_width invariance. */
static int infer_vector_len(const calc_ctx_t *ctx, size_t width,
                            const uint8_t *mask, const calc_node_t *n,
                            size_t *out_len, int depth) {
    if (!n || depth > CALC_MAX_PARSE_DEPTH) return 0;

    switch (n->kind) {
        case NODE_VEC:
            *out_len = n->n_items;
            return 1;

        case NODE_IDENT:
            if (!n->sym_is_scalar && n->sym_slot >= 0 &&
                n->sym_slot < ctx->prog->n_vector_syms &&
                ctx->vec_slots[n->sym_slot].initialized) {
                *out_len = ctx->vec_slots[n->sym_slot].len;
                return 1;
            }
            return 0;

        case NODE_GEN:
        case NODE_ASSIGN:
            return infer_vector_len(ctx, width, mask, n->child[0], out_len, depth + 1);

        case NODE_EXPRLIST: {
            const calc_node_t *last;
            if (n->n_items == 0) return 0;
            last = n->items[n->n_items - 1];
            if (last->kind == NODE_IDENT && !last->sym_is_scalar && n->n_items > 1) {
                size_t k = n->n_items - 1;
                while (k > 0) {
                    const calc_node_t *prev = n->items[--k];
                    if (prev->kind == NODE_ASSIGN && !prev->sym_is_scalar &&
                        prev->sym_slot == last->sym_slot) {
                        return infer_vector_len(ctx, width, mask, prev->child[0],
                                                out_len, depth + 1);
                    }
                }
            }
            return infer_vector_len(ctx, width, mask, last, out_len, depth + 1);
        }

        case NODE_LET: {
            const calc_node_t *body = n->child[0];
            if (body && body->kind == NODE_IDENT && !body->sym_is_scalar &&
                n->n_bindings > 0) {
                size_t k = n->n_bindings;
                while (k > 0) {
                    const calc_let_bind_t *b = &n->bindings[--k];
                    if (!b->sym_is_scalar && b->sym_slot == body->sym_slot) {
                        return infer_vector_len(ctx, width, mask, b->expr,
                                                out_len, depth + 1);
                    }
                }
            }
            return infer_vector_len(ctx, width, mask, body, out_len, depth + 1);
        }

        case NODE_IFELSE:
            if (infer_vector_len(ctx, width, mask, n->child[1], out_len, depth + 1)) {
                return 1;
            }
            if (n->n_fixed > 2) {
                return infer_vector_len(ctx, width, mask, n->child[2], out_len, depth + 1);
            }
            return 0;

        case NODE_RANGE: {
            double lo = 0.0, hi = 0.0, r0, r1, dlen;
            if (!infer_const_scalar(ctx, width, mask, n->child[0], &lo, depth + 1) ||
                !infer_const_scalar(ctx, width, mask, n->child[1], &hi, depth + 1)) {
                return 0;
            }
            r0 = floor(lo + 0.5);
            r1 = floor(hi + 0.5);
            if (!(n->flags & CALC_RANGE_EXACT_LOWER)) r0 += 1.0;
            if (!(n->flags & CALC_RANGE_EXACT_UPPER)) r1 -= 1.0;
            dlen = r1 - r0 + 1.0;
            if (dlen < 0.0) dlen = 0.0;
            if (dlen > (double)CALC_MAX_VEC_LEN) return 0;
            *out_len = (size_t)dlen;
            return 1;
        }

        default:
            return 0;
    }
}

static int eval_vector(calc_ctx_t *ctx, size_t width,
                       const uint8_t *mask, const calc_node_t *n,
                       calc_vec_val_t *out) {
    double nan_val = calc_expr_nan();
    double illegal = ctx->opts.illegal_value;
    size_t i, k;

    memset(out, 0, sizeof(*out));
    if (ctx->status != CALC_OK) return 0;

    switch (n->kind) {
        case NODE_IDENT: {
            calc_vec_slot_t *slot = &ctx->vec_slots[n->sym_slot];
            if (!slot->initialized) {
                ctx_set_err(ctx, CALC_ERR_RUNTIME, n->line, n->col,
                            "vector variable '%s' used before assignment",
                            prog_sym_name(ctx->prog, n->sym_slot, 0));
                return 0;
            }
            /* Zero-copy read for immutable input vector A. */
            if (slot->is_ext && n->sym_slot == 0 && !ctx->prog->a_reassigned) {
                out->ext = slot->ext_ptrs;
                out->len = slot->len;
                return 1;
            }
            for (k = 0; k < slot->len; k++) {
                double *buf = ctx_buf_acquire(ctx);
                const double *src = slot->is_ext ? slot->ext_ptrs[k] : slot->el[k];
                if (!buf) {
                    vec_val_release(ctx, out);
                    return 0;
                }
                memcpy(buf, src, width * sizeof(double));
                if (!vec_val_push(ctx, out, buf)) {
                    ctx_buf_release(ctx, buf);
                    vec_val_release(ctx, out);
                    return 0;
                }
            }
            return 1;
        }

        case NODE_EXPRLIST: {
            for (k = 0; k + 1 < n->n_items; k++) {
                const calc_node_t *item = n->items[k];
                if (item->is_scalar) {
                    double *tmp = eval_scalar(ctx, width, mask, item);
                    ctx_buf_release(ctx, tmp);
                } else {
                    calc_vec_val_t vtmp;
                    memset(&vtmp, 0, sizeof(vtmp));
                    (void)eval_vector(ctx, width, mask, item, &vtmp);
                    vec_val_release(ctx, &vtmp);
                }
                if (ctx->status != CALC_OK) return 0;
            }
            return eval_vector(ctx, width, mask, n->items[n->n_items - 1], out);
        }

        case NODE_ASSIGN: {
            if (!eval_vector(ctx, width, mask, n->child[0], out)) {
                vec_val_release(ctx, out);
                return 0;
            }
            if (!sym_write_vector(ctx, n->sym_slot, width, mask, out,
                                  n->line, n->col)) {
                vec_val_release(ctx, out);
                return 0;
            }
            return 1;
        }

        case NODE_LET: {
            for (k = 0; k < n->n_bindings; k++) {
                const calc_let_bind_t *b = &n->bindings[k];
                if (b->sym_is_scalar) {
                    double *val = eval_scalar(ctx, width, mask, b->expr);
                    if (!val || ctx->status != CALC_OK) {
                        ctx_buf_release(ctx, val);
                        return 0;
                    }
                    sym_write_scalar(ctx, b->sym_slot, width, mask, val);
                    ctx_buf_release(ctx, val);
                } else {
                    calc_vec_val_t vval;
                    memset(&vval, 0, sizeof(vval));
                    if (!eval_vector(ctx, width, mask, b->expr, &vval)) {
                        vec_val_release(ctx, &vval);
                        return 0;
                    }
                    if (!sym_write_vector(ctx, b->sym_slot, width, mask, &vval,
                                          n->line, n->col)) {
                        vec_val_release(ctx, &vval);
                        return 0;
                    }
                    vec_val_release(ctx, &vval);
                }
            }
            return eval_vector(ctx, width, mask, n->child[0], out);
        }

        case NODE_VEC: {
            for (k = 0; k < n->n_items; k++) {
                double *elem = eval_scalar(ctx, width, mask, n->items[k]);
                if (!elem || ctx->status != CALC_OK) {
                    ctx_buf_release(ctx, elem);
                    vec_val_release(ctx, out);
                    return 0;
                }
                if (!vec_val_push(ctx, out, elem)) {
                    ctx_buf_release(ctx, elem);
                    vec_val_release(ctx, out);
                    return 0;
                }
            }
            return 1;
        }

        case NODE_RANGE: {
            double *s_lo = NULL;
            double *s_hi = NULL;
            int have_len = 0;
            size_t rlen = 0;

            s_lo = eval_scalar(ctx, width, mask, n->child[0]);
            if (!s_lo || ctx->status != CALC_OK) goto rng_cleanup;
            s_hi = eval_scalar(ctx, width, mask, n->child[1]);
            if (!s_hi || ctx->status != CALC_OK) goto rng_cleanup;

            /* s_lo and s_hi are fresh pool buffers, so storing adjusted lower
             * bounds in s_lo does not mutate any symbol table variable. */
            for (i = 0; i < width; i++) {
                double r0, r1, dlen;
                size_t this_len;
                if (mask && !mask[i]) continue;
                if (!calc_expr_isfinite(s_lo[i]) || !calc_expr_isfinite(s_hi[i])) {
                    ctx_set_err(ctx, CALC_ERR_RUNTIME, n->line, n->col,
                                "range bound is NaN or infinite");
                    goto rng_cleanup;
                }
                r0 = floor(s_lo[i] + 0.5);
                r1 = floor(s_hi[i] + 0.5);
                if (!(n->flags & CALC_RANGE_EXACT_LOWER)) r0 += 1.0;
                if (!(n->flags & CALC_RANGE_EXACT_UPPER)) r1 -= 1.0;
                dlen = r1 - r0 + 1.0;
                if (dlen < 0.0) dlen = 0.0;
                if (dlen > (double)CALC_MAX_VEC_LEN) {
                    ctx_set_err(ctx, CALC_ERR_RUNTIME, n->line, n->col,
                                "range length exceeds maximum (%u)",
                                (unsigned int)CALC_MAX_VEC_LEN);
                    goto rng_cleanup;
                }
                this_len = (size_t)dlen;
                if (!have_len) {
                    rlen = this_len;
                    have_len = 1;
                } else if (this_len != rlen) {
                    ctx_set_err(ctx, CALC_ERR_RUNTIME, n->line, n->col,
                                "range expression produced inconsistent vector lengths across voxels (%lu vs %lu)",
                                (unsigned long)rlen, (unsigned long)this_len);
                    goto rng_cleanup;
                }
                s_lo[i] = r0;
            }

            if (have_len && rlen > 0) {
                for (k = 0; k < rlen; k++) {
                    double *elem = ctx_buf_acquire(ctx);
                    if (!elem) goto rng_cleanup;
                    for (i = 0; i < width; i++) {
                        elem[i] = (!mask || mask[i]) ? (s_lo[i] + (double)k) : nan_val;
                    }
                    if (!vec_val_push(ctx, out, elem)) {
                        ctx_buf_release(ctx, elem);
                        goto rng_cleanup;
                    }
                }
            }

        rng_cleanup:
            ctx_buf_release(ctx, s_lo);
            ctx_buf_release(ctx, s_hi);
            if (ctx->status != CALC_OK) {
                vec_val_release(ctx, out);
                return 0;
            }
            return 1;
        }

        case NODE_GEN: {
            calc_vec_val_t els;
            memset(&els, 0, sizeof(els));
            if (!eval_vector(ctx, width, mask, n->child[0], &els)) {
                vec_val_release(ctx, &els);
                return 0;
            }
            for (k = 0; k < els.len; k++) {
                double *elem = NULL;
                sym_write_scalar(ctx, n->sym_slot, width, mask, vec_val_elem(&els, k));
                elem = eval_scalar(ctx, width, mask, n->child[1]);
                if (!elem || ctx->status != CALC_OK) {
                    ctx_buf_release(ctx, elem);
                    vec_val_release(ctx, &els);
                    vec_val_release(ctx, out);
                    return 0;
                }
                if (!vec_val_push(ctx, out, elem)) {
                    ctx_buf_release(ctx, elem);
                    vec_val_release(ctx, &els);
                    vec_val_release(ctx, out);
                    return 0;
                }
            }
            vec_val_release(ctx, &els);
            return 1;
        }

        case NODE_IFELSE: {
            double *cond = NULL;
            uint8_t *then_mask = NULL;
            uint8_t *else_mask = NULL;
            uint8_t *isnan_mask = NULL;
            calc_vec_val_t v_then;
            calc_vec_val_t v_else;
            int has_then_val = 0, has_else_val = 0;
            int any_then = 0, any_else = 0;
            int all_then = 1, all_else = 1;
            int has_else = (n->n_fixed > 2);
            size_t rlen = 0;

            memset(&v_then, 0, sizeof(v_then));
            memset(&v_else, 0, sizeof(v_else));

            cond = eval_scalar(ctx, width, mask, n->child[0]);
            if (!cond || ctx->status != CALC_OK) goto ifelse_v_cleanup;

            then_mask = ctx_mask_acquire(ctx);
            else_mask = ctx_mask_acquire(ctx);
            isnan_mask = ctx_mask_acquire(ctx);
            if (!then_mask || !else_mask || !isnan_mask) goto ifelse_v_cleanup;

            for (i = 0; i < width; i++) {
                int active = (!mask || mask[i] != 0);
                if (!active) {
                    then_mask[i] = 0;
                    else_mask[i] = 0;
                    isnan_mask[i] = 0;
                    all_then = 0;
                    all_else = 0;
                } else if (calc_expr_isnan(cond[i])) {
                    then_mask[i] = 0;
                    else_mask[i] = 0;
                    isnan_mask[i] = 1;
                    all_then = 0;
                    all_else = 0;
                } else if (cond[i] != 0.0) {
                    then_mask[i] = 1;
                    else_mask[i] = 0;
                    isnan_mask[i] = 0;
                    any_then = 1;
                    all_else = 0;
                } else {
                    then_mask[i] = 0;
                    else_mask[i] = 1;
                    isnan_mask[i] = 0;
                    any_else = 1;
                    all_then = 0;
                }
            }
            ctx_buf_release(ctx, cond);
            cond = NULL;

            if (any_then) {
                if (!eval_vector(ctx, width, all_then ? NULL : then_mask,
                                 n->child[1], &v_then)) {
                    goto ifelse_v_cleanup;
                }
                has_then_val = 1;
            }
            if (any_else && has_else) {
                if (!eval_vector(ctx, width, all_else ? NULL : else_mask,
                                 n->child[2], &v_else)) {
                    goto ifelse_v_cleanup;
                }
                has_else_val = 1;
            }

            if (has_then_val && has_else_val && v_then.len != v_else.len) {
                ctx_set_err(ctx, CALC_ERR_RUNTIME, n->line, n->col,
                            "vector branches in if-else have different lengths (%lu vs %lu)",
                            (unsigned long)v_then.len, (unsigned long)v_else.len);
                goto ifelse_v_cleanup;
            }

            if (has_then_val) {
                rlen = v_then.len;
            } else if (has_else_val) {
                rlen = v_else.len;
            } else {
                rlen = 0;
                if (!infer_vector_len(ctx, width, mask, n->child[1], &rlen, 0) &&
                    has_else) {
                    (void)infer_vector_len(ctx, width, mask, n->child[2], &rlen, 0);
                }
            }

            for (k = 0; k < rlen; k++) {
                double *elem = ctx_buf_acquire(ctx);
                const double *t_el = has_then_val ? vec_val_elem(&v_then, k) : NULL;
                const double *e_el = has_else_val ? vec_val_elem(&v_else, k) : NULL;
                if (!elem) goto ifelse_v_cleanup;
                for (i = 0; i < width; i++) {
                    if (mask && !mask[i]) {
                        elem[i] = nan_val;
                    } else if (isnan_mask[i]) {
                        elem[i] = illegal;
                    } else if (then_mask[i]) {
                        elem[i] = t_el ? t_el[i] : 0.0;
                    } else {
                        elem[i] = (has_else && e_el) ? e_el[i] : 0.0;
                    }
                }
                if (!vec_val_push(ctx, out, elem)) {
                    ctx_buf_release(ctx, elem);
                    goto ifelse_v_cleanup;
                }
            }

        ifelse_v_cleanup:
            ctx_buf_release(ctx, cond);
            vec_val_release(ctx, &v_then);
            vec_val_release(ctx, &v_else);
            ctx_mask_release(ctx, then_mask);
            ctx_mask_release(ctx, else_mask);
            ctx_mask_release(ctx, isnan_mask);
            if (ctx->status != CALC_OK) {
                vec_val_release(ctx, out);
                return 0;
            }
            return 1;
        }

        default:
            ctx_set_err(ctx, CALC_ERR_TYPE, n->line, n->col,
                        "internal error: non-vector node in vector evaluation");
            return 0;
    }
}

calc_status_t calc_eval_chunk(calc_ctx_t *ctx,
                              size_t width,
                              const double *const *inputs,
                              double *primary_out,
                              const calc_out_binding_t *extra_outs,
                              size_t n_extra_outs,
                              char *errbuf, size_t errbuf_len) {
    const calc_program_t *prog;
    double nan_val = calc_expr_nan();
    int s;
    size_t i, k;

    if (errbuf && errbuf_len > 0) errbuf[0] = '\0';

    if (!ctx || !ctx->prog || !ctx->prog->root) {
        calc_write_err(errbuf, errbuf_len, "invalid evaluation context");
        return CALC_ERR_ARG;
    }
    prog = ctx->prog;

    if (width == 0 || width > ctx->max_width) {
        calc_write_err(errbuf, errbuf_len,
                       "chunk width %lu out of range [1, %lu]",
                       (unsigned long)width, (unsigned long)ctx->max_width);
        return CALC_ERR_ARG;
    }
    if (!inputs) {
        calc_write_err(errbuf, errbuf_len, "inputs pointer array is NULL");
        return CALC_ERR_ARG;
    }
    for (s = 0; s < prog->n_inputs; s++) {
        if (!inputs[s]) {
            calc_write_err(errbuf, errbuf_len, "inputs[%d] is NULL", s);
            return CALC_ERR_ARG;
        }
    }
    if (primary_out != NULL && !prog->root->is_scalar) {
        calc_write_err(errbuf, errbuf_len,
                       "primary_out must be NULL when expression evaluates to a vector");
        return CALC_ERR_TYPE;
    }
    if (n_extra_outs > 0 && !extra_outs) {
        calc_write_err(errbuf, errbuf_len, "extra_outs is NULL with n_extra_outs > 0");
        return CALC_ERR_ARG;
    }
    for (k = 0; k < n_extra_outs; k++) {
        if (extra_outs[k].sym_slot < 0 ||
            extra_outs[k].sym_slot >= prog->n_scalar_syms ||
            !extra_outs[k].dst) {
            calc_write_err(errbuf, errbuf_len,
                           "invalid extra_outs[%lu] binding (slot=%d)",
                           (unsigned long)k, extra_outs[k].sym_slot);
            return CALC_ERR_ARG;
        }
    }

    ctx->status = CALC_OK;
    ctx->errbuf = errbuf;
    ctx->errbuf_len = errbuf_len;

    /* Reset all scalar symbol slots to NaN for chunk/OpenMP invariance. */
    for (s = 0; s < prog->n_scalar_syms; s++) {
        double *slot = &ctx->scalar_slots[(size_t)s * ctx->max_width];
        for (i = 0; i < width; i++) slot[i] = nan_val;
    }

    /* Reset per-node, per-lane PRNG invocation counters for chunk invariance. */
    for (s = 0; s < prog->n_rand_nodes; s++) {
        memset(&ctx->rand_inv[(size_t)s * ctx->max_width], 0,
               width * sizeof(uint64_t));
    }

    /* Bind vector slot 0 (A) to caller inputs; reset other vector slots. */
    if (prog->n_vector_syms > 0) {
        ctx->vec_slots[0].initialized = 1;
        ctx->vec_slots[0].is_ext = 1;
        ctx->vec_slots[0].ext_ptrs = inputs;
        ctx->vec_slots[0].len = (size_t)prog->n_inputs;
        for (s = 1; s < prog->n_vector_syms; s++) {
            ctx->vec_slots[s].initialized = 0;
            ctx->vec_slots[s].is_ext = 0;
            ctx->vec_slots[s].ext_ptrs = NULL;
            ctx->vec_slots[s].len = 0;
        }
    }

    if (prog->root->is_scalar) {
        double *res = eval_scalar(ctx, width, NULL, prog->root);
        if (ctx->status == CALC_OK && res) {
            if (primary_out) {
                memcpy(primary_out, res, width * sizeof(double));
            }
        }
        ctx_buf_release(ctx, res);
    } else {
        calc_vec_val_t vres;
        memset(&vres, 0, sizeof(vres));
        (void)eval_vector(ctx, width, NULL, prog->root, &vres);
        vec_val_release(ctx, &vres);
    }

    if (ctx->status == CALC_OK) {
        for (k = 0; k < n_extra_outs; k++) {
            const double *src =
                &ctx->scalar_slots[(size_t)extra_outs[k].sym_slot * ctx->max_width];
            memcpy(extra_outs[k].dst, src, width * sizeof(double));
        }
    }

    /* Clear borrowed pointers before returning. */
    if (prog->n_vector_syms > 0 && ctx->vec_slots[0].is_ext) {
        ctx->vec_slots[0].ext_ptrs = NULL;
    }
    ctx->errbuf = NULL;
    ctx->errbuf_len = 0;
    return ctx->status;
}
