# Regular use, set compiler name, compiler flags, openmp flags zlib flags
CNAME=gcc
#universal flags always included
UFLAGS= niimath.c core.c core32.c nifti_io.c -DFSLSTYLE -DPIGZ -DREJECT_COMPLEX -lm
#experimental conform feature
UFLAGS+= conform.c -DHAVE_CONFORM
#Bias field correction (from AFNI 3dUnifize, public domain)
UFLAGS+= unifize.c
UFLAGS64= -DHAVE_64BITS core64.c

#OpenMP flags (platform-specific); used by both core ops and allineate
UNAME_S := $(shell uname -s)
ifeq ($(UNAME_S),Darwin)
LIBOMP_PREFIX ?= $(shell brew --prefix libomp 2>/dev/null)
OMPFLAGS ?= -Xpreprocessor -fopenmp -I$(LIBOMP_PREFIX)/include
OMPLINK ?= -L$(LIBOMP_PREFIX)/lib -lomp
else
OMPFLAGS ?= -fopenmp
OMPLINK ?= -fopenmp
endif

#Affine registration (from AFNI 3dAllineate, public domain)
AFASTMATH= -ffast-math -fno-finite-math-only
AFLAGS= -DHAVE_ALLINEATE
ALOBJS= allineate.o powell_newuoa.o coreg_fast.o reface.o

#ROMEO phase unwrapping (-romeo). Faithful MIT-licensed port of ROMEO.jl + the
#MriResearchTools.jl helpers its CLI app uses; see src/romeo.LICENSE. Enabled by default;
#run "ROMEO=0 make" to omit it. romeo.o is a PREBUILT OBJECT compiled STRICT-FP: the rest of
#niimath is whole-program -ffast-math, and a single reassociated/contracted expression can move
#an 8-bit edge weight across a rescale() bin boundary, change the spanning tree, and shift a
#whole connected region by 2*pi. These flags must come AFTER $(CFLAGS) so they win.
ROMEOFLAGS= -DHAVE_ROMEO
ROMEOOBJS= romeo.o
ROMEO_STRICT_FP= -fno-fast-math -ffp-contract=off

#minccalc-style expression math (--calc, -calc). Clean-room BSD-2-Clause C99 expression engine
#in calc_expr.c + NIfTI/CLI driver in calc.c. Enabled by default; run "CALC=0 make" to omit it.
#calc_expr.o is a PREBUILT OBJECT compiled STRICT-FP: the rest of niimath is whole-program
#-ffast-math, and expression evaluation requires exact IEEE-754 NaN/Inf, division-by-zero,
#signed-zero, and comparison semantics. CALC_STRICT_FP must come AFTER $(CFLAGS) so it wins.
CALC ?= 1
CALCFLAGS= -DHAVE_CALC
CALCSRC= calc.c
CALCOBJS= calc_expr.o
CALC_STRICT_FP= -fno-fast-math -ffp-contract=off

#Zlib flags
ZFLAGS= -DHAVE_ZLIB -lz
# Optional zlib-ng for native builds WITHOUT CMake. Point ZLIBNG_ROOT at a ZLIB_COMPAT build
# (drop-in libz.a + zlib.h). Build one using zlib-ng's own autotools configure — no CMake needed:
#   git clone https://github.com/zlib-ng/zlib-ng && cd zlib-ng && ./configure --zlib-compat && make
#   make -C src ZLIBNG_ROOT=/abs/path/to/zlib-ng
# NOTE: auto-detecting an *installed* zlib-ng does NOT work — the packaged builds (Homebrew, distros)
# are non-compat (zng_-prefixed zlib-ng.h), so they are not drop-in for niimath's + spng.c's <zlib.h>
# API. A drop-in requires the ZLIB_COMPAT build, which is why the CMake release path builds it itself.
ifdef ZLIBNG_ROOT
ZNG_LIB := $(firstword $(wildcard $(ZLIBNG_ROOT)/libz.a $(ZLIBNG_ROOT)/lib/libz.a))
ZNG_INC := $(firstword $(wildcard $(ZLIBNG_ROOT)/zlib.h $(ZLIBNG_ROOT)/include/zlib.h))
ifeq ($(ZNG_LIB),)
$(error ZLIBNG_ROOT set but no libz.a found under $(ZLIBNG_ROOT) or $(ZLIBNG_ROOT)/lib -- run ./configure --zlib-compat && make in the zlib-ng source)
endif
ifeq ($(ZNG_INC),)
$(error ZLIBNG_ROOT set but no zlib.h found under $(ZLIBNG_ROOT) or $(ZLIBNG_ROOT)/include -- use the same ZLIB_COMPAT build for headers and libz.a)
endif
ZFLAGS= -DHAVE_ZLIB -I$(dir $(ZNG_INC)) $(ZNG_LIB)
endif
# Emscripten zlib for the `wasm` target: defaults to emscripten's ported (madler) zlib via
# -sUSE_ZLIB. Override to link a custom static wasm zlib — e.g. zlib-ng (ZLIB_COMPAT), ~1.5x
# faster on the .nii.gz path — by pre-building it (emcmake cmake -DZLIB_COMPAT=ON ...) and:
#   make wasm WASM_ZLIB="-DHAVE_ZLIB -I<zng-wasm-build> <zng-wasm-build>/libz.a"
WASM_ZLIB= -DHAVE_ZLIB -lz -s USE_ZLIB=1
#Zstd flags (auto-detected; run "ZSTD=0 make" to disable)
ZSTD_FOUND := $(shell pkg-config --exists libzstd 2>/dev/null && echo 1 || (echo 'int main(){return 0;}' | $(CNAME) -xc - -lzstd -o /dev/null 2>/dev/null && echo 1 || echo 0))
ifeq "$(ZSTD_FOUND)" "1"
ZSTDFLAGS= -DHAVE_ZSTD $(shell pkg-config --cflags libzstd 2>/dev/null)
ZSTDLIB := $(shell pkg-config --libs --static libzstd 2>/dev/null || echo "-lzstd")
else
ZSTDFLAGS=
ZSTDLIB=
endif
#compiler flags
CFLAGS   = -O3 -ffunction-sections -fdata-sections
LDFLAGS += -Wl,--gc-sections
# CFLAGS= -O0 -Wall
# GIfTI, obj, vtk, stl, etc support
GFILES= -DHAVE_FORMATS base64.c
#Tensor decomposition
TFILES= -DHAVE_TENSOR tensor.c
#Diffusion tensor fit (linear, emulates FSL dtifit; fit math from AFNI 3dDWItoDT, public domain; needs TFILES)
DTFLAGS= -DHAVE_DTIFIT dtifit.c
#Anatomical QC metrics (MRIQC-style IQMs from a T1 + segmentation; self-contained)
QCFLAGS= -DHAVE_QC qc.c

#MEDIC multi-echo distortion correction (--medic, -unwarp). Clean-room emulation of the workflow
#in Van et al. 2026 (doi:10.1162/IMAG.a.1262); see test/medic_reference_manifest.md in the medic_bench repository. REQUIRES
#ROMEO (it calls romeo_unwrap_frame), so "ROMEO=0" implies "MEDIC=0". Ordinary FP: unlike
#romeo.c, nothing here is reassociation-sensitive, so medic.c rides the normal source line.
MEDICFLAGS= -DHAVE_MEDIC medic.c

#MOCO rigid-body motion correction (-moco). Clean-room implementation of Cox & Jesmanowicz
#1999 (MRM 42:1014-1018); AFNI's 3dvolreg (MCW; GPL-2 when this was written, CC BY 4.0 since the 2026-05-12 relicense) was used only as a black-box oracle.
#Ordinary FP, so it rides the normal source line (unlike romeo.o).
MOCOFLAGS= -DHAVE_MOCO moco.c resample.c confounds.c
#STC slice-time correction (-stc). Clean-room implementation of AFNI 3dTshift's default Fourier
#method; 3dTshift.c and its FFT (MCW; GPL-2 when this was written, CC BY 4.0 since the 2026-05-12 relicense) were used only as a black-box oracle. Every
#measured convention is recorded in moco_bench's test/stc_reference_manifest.md. Ordinary FP, so it rides the
#normal source line (unlike romeo.o).
STCFLAGS= -DHAVE_STC stc.c

#FMAP B0 fieldmap EPI distortion correction (-fugue). Clean-room implementation of FSL fugue's
#observable behaviour; FSL's sources (Oxford non-commercial licence, incompatible with BSD-2) were
#NOT read -- the executables served only as a black-box oracle. Every measured convention is
#recorded in fmap_bench's test/fmap_reference_manifest.md. Ordinary FP, so it rides the normal
#source line (unlike romeo.o).
FMAPFLAGS= -DHAVE_FMAP fmap.c

#N4 bias-field correction (-n4, and the --qc intensity pipeline). Apache-2.0 C port of ITK/ANTs
#N4 in n4/ (see n4/NOTICE; the rest of niimath is BSD-2). Ordinary FP, so it rides the normal line.
N4FLAGS= -DHAVE_N4 n4/n4.c n4/n4_bspline.c n4/n4_fft.c

#SKULLSTRIP AFNI-style surface skull stripping (-skullstrip). Normalisation, intensity prep,
#deformation and touchup are ALL ADAPTED from public-domain AFNI (thd_brainormalize.c,
#thd_automask.c, SUMA_BrainWrap.c -- the last carries no copyright notice, so it is a US
#Government work and not copyrightable). The ONE carve-out is SUMA_3dedge3, which wraps
#Malandain's GPL-3.0 code and is never reached by the -no_use_edge contract we implement; the
#surface primitives are clean-room. Measured conventions live in skullstrip_bench's
#test/skullstrip_reference_manifest.md. Ordinary FP; rides the normal source line. OFF by
#default pending the native-release gate in skullstrip_plan.md -- NOT because of accuracy;
#the two weakest images now sit inside the agreement band.
SKULLSTRIPFLAGS=

#REFILL dynamic distortion correction (-refill-gefm, -refill-epifm, -refill-centre, -refill-unwarp).
#Port of the MATLAB reference (simon-mri/REFILL-Dynamic-Distortion-Correction, MIT); uses the
#ROMEO port for unwrapping, so "ROMEO=0" implies "REFILL=0". Ordinary FP; rides the normal source
#line. OFF by default until the three-subject validation gate in plan_refill.md is green:
#"REFILL=1 make" enables it. Contract and tolerances: test/refill_reference_manifest.md.
REFILLFLAGS=
# Both were Apple-Silicon-only while their numerical behaviour was unproven elsewhere. That gate
# is now LIFTED, because the validation is automated rather than anecdotal: release_smoke.py
# checks the whole -stc contract in CLOSED FORM (an exact integer sample shift makes the pipeline
# analytic, so it needs neither an FFT nor AFNI) plus -moco against a known whole-voxel shift, and
# AppVeyor runs it on Windows/MSVC, Ubuntu and macOS; js/tests/temporal.test.ts runs the same
# checks against the Emscripten bundle. Neither source has platform-specific code, and MSVC leaves
# _OPENMP undefined, so the int64_t parallel-loop index never reaches its OpenMP 2.0 parser.
#dtifit's dependencies for the WASM target (which otherwise ships no tensor support);
#grouped so "DTIFIT=0 make wasm" restores the original tensor-free WASM build
DT_WASM= $(TFILES) $(DTFLAGS)
#QC metrics for the WASM target; grouped so "QC=0 make wasm" drops it (qc.c is
#self-contained and wasm-safe: only core.h helpers, comparator-free quickselect, no OpenMP)
QC_WASM= $(QCFLAGS)
# MEDIC in the default Emscripten build: --medic and -unwarp are useful in the browser and
# -unwarp is cheap, so they ship. DELIBERATE LIMIT, not an oversight: wasm32 is a 4 GiB address
# space and every wasm target sets -DFORCE_INT32_MAX, while --medic holds the whole run resident
# (n3 * T * (2*echoes + 3) * 4 bytes). The 170-frame two-echo demo needs ~1.9 GB, so long
# multi-echo runs will not fit in the browser -- estimate on a native binary and apply -unwarp in
# wasm. Omitted from tiny/nano (like every other optional feature) and from the WASI reactor,
# which is a lean zlib-free compute backend.
MEDIC_WASM= $(MEDICFLAGS)
# -moco and -stc in the Emscripten build. Both are pure computation on a 4D series with no
# platform-specific code, and both are validated in the browser bundle by js/tests. DELIBERATE
# LIMIT, not an oversight: wasm32 is a 4 GiB address space and every wasm target sets
# -DFORCE_INT32_MAX, and BOTH commands hold the input and the corrected output resident at once
# (-moco adds per-volume scratch, -stc a per-worker FFT buffer), so a long series will not fit in
# the browser -- size the run on a native binary first. Emscripten has no OpenMP, so both run
# single-threaded there; -stc is unaffected numerically because no reduction crosses voxels.
MOCO_WASM= $(MOCOFLAGS)
STC_WASM= $(STCFLAGS)
FMAP_WASM= $(FMAPFLAGS)
N4_WASM= $(N4FLAGS)
# -skullstrip has its OWN wasm variable, deliberately NOT folded into STC_WASM: wasm is
# the reason this feature exists, but it has not been built or measured there yet (plan
# Milestone 7), so it must not ride into a wasm build as a side effect of enabling STC.
SKULLSTRIP_WASM=
#Optional copyleft payload: "GPL=1 make" enables -spm_coreg/-spm_deface (SPM's spm_coreg,
#GNU GPL-2 or later). OFF by default so the repository builds stay BSD-2. It lives in
#src/GPL, provided by the niimath_gpl submodule. A binary built with GPL=1 is a combined
#copyleft work covered by SPM's own terms: GPL-2 or later. (It was briefly GPL-3, when the
#payload also carried Exstrom's LGPL-3 bw.c for -bandpass; that op was retired.)
GPL_SRCS=
ifeq "$(GPL)" "1"
    ifeq ($(wildcard GPL/spm_coreg.c),)
        $(error GPL=1 set but src/GPL is empty -- initialize the GPL submodule: git submodule update --init src/GPL)
    endif
    # GPL estimate only (returns the rigid transform); reslice/interpolation use BSD code.
    GPL_SRCS= -DHAVE_GPL -IGPL -I. GPL/cost.c GPL/hist2.c GPL/loaduint8.c GPL/matrix.c GPL/powell.c GPL/smooth.c GPL/spm_coreg.c GPL/spmcoreg_niimath.c
endif
#WASM allineate inclusion. allineate (-allineate/-deface) is BSD/public-domain
#(adapted from AFNI 3dAllineate), so it ships in BOTH the default BSD wasm and the
#GPL wasm. The GPL build additionally REQUIRES it because the GPL reslice calls the
#BSD nii_reslice_affine in allineate.c. Link allineate/powell as pre-built objects
#(wasm_al_objs rule) so they get -ffast-math like the native build; -DHAVE_ALLINEATE
#flows to the other inline TUs (coreFLT deface dispatch, GPL reslice hook). Set
#AL=0 to omit it (e.g. for a smaller minimal wasm).
WASM_AL=
WASM_AL_PREREQ=
ifneq "$(AL)" "0"
    WASM_AL= $(filter-out -DHAVE_QWARP,$(AFLAGS)) al_wasm.o pn_wasm.o cf_wasm.o rf_wasm.o
    WASM_AL_PREREQ= wasm_al_objs
endif

#Marching cubes: Lewiner (MarchingCubes.c, resolves ambiguous cells against the trilinear
#interpolant) is the default and what notarize.sh has always shipped; "MC=0 make" builds the
#classic table-only oldcubes.c instead.  -mesh -o 1 selects the classic table within Lewiner.
MFLAGS= -DNII2MESH meshify.c quadric.c bwlabel.c radixsort.c fdr.c MarchingCubes.c
ifeq "$(MC)" "0"
	MFLAGS= -DNII2MESH meshify.c quadric.c bwlabel.c radixsort.c fdr.c -DUSE_CLASSIC_CUBES oldcubes.c
endif
#Half-edge simplifier (-mesh -n 1): reference engine, equal fidelity, slower; "Q2=1 make" builds it in
ifeq "$(Q2)" "1"
	MFLAGS+= -DHAVE_QUADRIC2 quadric2.c
endif
#Bitmap ceation: either stb_image or spng, the latter creates more compact PNGs, requires ZFLAGS
BMPFLAGS= -DHAVE_BMP filter.c bmp.c spng.c

#run "STB=1 make" for STB instead of libspng bitmaps
ifeq "$(STB)" "1"
	BMPFLAGS= -DHAVE_BMP filter.c bmp.c  -DHAVE_STB
endif
ifeq ($(CXX),g++)
	CFLAGS += -std=gnu99
endif

#OpenMP enabled by default; run "OMP=0 make -j" to disable
ifeq "$(OMP)" "0"
	# clear both so recipes that reference $(OMPLINK) explicitly do not link libomp
	OMPFLAGS=
	OMPLINK=
else
	CFLAGS+= $(OMPFLAGS)
	LDFLAGS+= $(OMPLINK)
endif

# Whole-program fast-math (release builds). The standalone allineate project builds ALL of
# its sources with -ffast-math, and the registration calls shared nifti_io matrix helpers
# (nifti_mat44_inverse / nifti_mat44_mul) DURING the fit. Compiling nifti_io strict-FP while
# allineate.o is fast-FP made those 4x4 ops round differently, so on the flat cross-modal cost
# surface NEWUOA settled at a slightly different optimum and niimath's -allineate diverged from
# the allineate standard. Matching the fast-math build makes the registration bit-identical.
# (The `debug` target re-assigns CFLAGS, so it stays strict.)
CFLAGS+= $(AFASTMATH)

#run "MESH=0 make" for minimal compile without nii2mesh functions
ifeq "$(MESH)" "0"
	MFLAGS=
endif

# bwlabel.c (connected-component labelling) is needed by EVERY build: coreFLT.c includes
# bwlabel.h unconditionally and calls bwlabel() from -bwlabel and from the cluster path, none
# of it behind NII2MESH. It normally rides the nii2mesh source line, so it only needs adding
# back when MESH=0 -- and it must NOT be added twice, which would be a duplicate symbol. This
# used to be smuggled in on a since-removed feature's source line; when that went, a plain
# `MESH=0 make` would have lost bwlabel.c and failed to link.
BWFLAGS=
ifeq "$(MFLAGS)" ""
	BWFLAGS= bwlabel.c
endif

# Same rule for SKULLSTRIP, and for the same reason: the wasm/tiny/nano recipes never
# reference $(SKULLSTRIPFLAGS), so without this an explicit SKULLSTRIP=1 there built a
# binary WITHOUT -skullstrip and reported success. SKULLSTRIP_WASM is a placeholder that no
# recipe consumes yet; wiring it in is part of promoting the feature to wasm.
ifeq "$(SKULLSTRIP)" "1"
ifneq "$(filter wasm wasm-wasi wasm-emcc-core tiny nano,$(MAKECMDGOALS))" ""
$(error SKULLSTRIP=1 is native-only: the wasm/tiny/nano recipes do not build skullstrip.c, so this would silently produce a binary without -skullstrip)
endif
endif
ifeq "$(REFILL)" "1"
ifneq "$(filter wasm wasm-wasi wasm-emcc-core tiny nano,$(MAKECMDGOALS))" ""
$(error REFILL=1 is native-only: the wasm/tiny/nano recipes do not build refill.c, so this would silently produce a binary without -refill-*)
endif
ifeq "$(ROMEO)" "0"
$(error REFILL=1 requires ROMEO (refill.c calls romeo_unwrap_frame); drop ROMEO=0)
endif
endif
# ...and the same POINTER-SIZE gate CMake and SuperBuild already enforce, so the three build
# systems promise the same contract. Without this, `make` on a 32-bit host happily compiled
# skullstrip.c while `cmake` refused, which is exactly the inventory drift AGENTS.md warns
# about. Uses the compiler rather than uname so it follows an explicit -m32.
ifeq "$(SKULLSTRIP)" "1"
SS_PTRSIZE := $(shell echo __SIZEOF_POINTER__ | $(CNAME) $(CFLAGS) -E -P -x c - 2>/dev/null | tail -1)
ifeq "$(SS_PTRSIZE)" "4"
$(error SKULLSTRIP=1 requires a 64-bit build; CMake and SuperBuild enforce the same rule)
endif
endif

#run "AL=0 make" for compile without allineate registration
ifeq "$(AL)" "0"
	AFLAGS=
	ALOBJS=
endif

#run "ROMEO=0 make" for compile without ROMEO phase unwrapping (-romeo)
ifeq "$(ROMEO)" "0"
	ROMEOFLAGS=
	ROMEOOBJS=
	ROMEO_SRC=
	# MEDIC calls romeo_unwrap_frame(); without ROMEO there is nothing to call.
	MEDICFLAGS=
else
	ROMEO_SRC= romeo.c
endif

#run "CALC=0 make" for compile without minccalc-style expression math (--calc, -calc)
ifeq "$(CALC)" "0"
	CALCFLAGS=
	CALCSRC=
	CALCOBJS=
endif

#run "MEDIC=0 make" for compile without MEDIC distortion correction (--medic, -unwarp)
#run "MOCO=0 make" for compile without rigid-body motion correction (-moco)
#run "MOCO=1 make" to force it ON where the platform gate above defaults it off. Both directions
#must exist: niimath.c's help line tells an unsupported host to "rebuild with MOCO=1", and
#without this branch that advice silently did nothing.
ifeq "$(MOCO)" "1"
	MOCOFLAGS= -DHAVE_MOCO moco.c resample.c confounds.c
endif
ifeq "$(MOCO)" "0"
	MOCOFLAGS=
endif

#run "STC=0 make" / "STC=1 make" for slice-time correction (-stc); see the MOCO note above
ifeq "$(STC)" "1"
	STCFLAGS= -DHAVE_STC stc.c
endif
ifeq "$(STC)" "0"
	STCFLAGS=
endif

#run "FMAP=0 make" / "FMAP=1 make" for fieldmap unwarping (-fugue); see the MOCO note above
ifeq "$(FMAP)" "1"
	FMAPFLAGS= -DHAVE_FMAP fmap.c
endif
ifeq "$(FMAP)" "0"
	FMAPFLAGS=
endif

#run "N4=0 make" / "N4=1 make" for N4 bias-field correction (-n4); see the MOCO note above
ifeq "$(N4)" "1"
	N4FLAGS= -DHAVE_N4 n4/n4.c n4/n4_bspline.c n4/n4_fft.c
endif
ifeq "$(N4)" "0"
	N4FLAGS=
endif

#run "SKULLSTRIP=1 make" to enable AFNI-style surface skull stripping (-skullstrip).
#OFF by default pending the native-release gate in skullstrip_plan.md, not because of
#accuracy: all in-scope validation images are inside the current agreement band.
#Note the SEMANTIC REUSE of the name -- it previously aliased -deface. See README.
ifeq "$(SKULLSTRIP)" "1"
	SKULLSTRIPFLAGS= -DHAVE_SKULLSTRIP skullstrip.c
endif
ifeq "$(SKULLSTRIP)" "0"
	SKULLSTRIPFLAGS=
endif

#run "REFILL=1 make" to enable REFILL dynamic distortion correction (-refill-*). OFF by default
#pending the validation gate in plan_refill.md; requires ROMEO.
ifeq "$(REFILL)" "1"
	REFILLFLAGS= -DHAVE_REFILL refill.c
endif

ifeq "$(MEDIC)" "0"
	MEDICFLAGS=
endif

# run "QWARP=1 make" to include -qwarp nonlinear (deformable) registration, an attributed
# public-domain port of AFNI 3dQwarp (qwarp.c/.h). OFF by default: it is memory/CPU-heavy,
# benefits greatly from OpenMP, and is impractically slow in WASM. Requires allineate
# (uses powell_newuoa.o), so do not combine with AL=0.
ifeq "$(QWARP)" "1"
ifeq "$(AL)" "0"
$(error QWARP=1 requires allineate (qwarp uses powell_newuoa); do not combine with AL=0)
endif
ifneq "$(filter wasm wasm-wasi wasm-emcc-core tiny nano,$(MAKECMDGOALS))" ""
$(error QWARP=1 is native-only (qwarp benefits greatly from OpenMP and is impractically slow in serial/WASM builds); build a full native OpenMP target)
endif
	AFLAGS += -DHAVE_QWARP
	ALOBJS += qwarp.o
	QWARP_SRC= qwarp.c
endif

#run "ZSTD=0 make" for compile without zstd support
ifeq "$(ZSTD)" "0"
	ZSTDFLAGS=
	ZSTDLIB=
endif

#run "DTIFIT=0 make" for compile without diffusion tensor fit
ifeq "$(DTIFIT)" "0"
	DTFLAGS=
	DT_WASM=
endif

#run "QC=0 make" for compile without anatomical QC metrics (--qc)
ifeq "$(QC)" "0"
	QCFLAGS=
endif

ifeq ($(UNAME_S),Darwin)
	# macOS linker does not support --gc-sections
	LDFLAGS =
endif

all: $(ALOBJS) $(ROMEOOBJS) $(CALCOBJS)
	$(CNAME) $(CFLAGS) $(TFILES) $(DTFLAGS) $(QCFLAGS) $(MEDICFLAGS) $(MOCOFLAGS) $(STCFLAGS) $(FMAPFLAGS) $(N4FLAGS) $(SKULLSTRIPFLAGS) $(REFILLFLAGS) $(BWFLAGS) $(GPL_SRCS) $(GFILES) $(AFLAGS) $(ALOBJS) $(ROMEOFLAGS) $(ROMEOOBJS) $(CALCFLAGS) $(CALCSRC) $(CALCOBJS) $(MFLAGS) $(UFLAGS) $(UFLAGS64) $(ZFLAGS) $(ZSTDFLAGS) $(ZSTDLIB) $(OMPLINK) $(LDFLAGS) $(BMPFLAGS) -flto -o niimath

# Canonical local regression: build, then run the stdlib-only release smoke test
# (`.github/scripts/release_smoke.py`) against the freshly built binary. It synthesizes small
# NIfTI fixtures and exercises the packaging-sensitive paths — gzip read/write, -conform/-gz 0/
# -odt char, feature dispatch, optional zstd — with no external test data. Deeper coverage lives
# elsewhere: the corner-case/conformance suite in the separate `niimath_tests` repo, and the WASI
# feature-parity suite via `bun run test:wasi` in ../js (needs Zig).
.PHONY: test stc-test skullstrip-test calc-test clean
test: all stc-test skullstrip-test calc-test
	python3 ../.github/scripts/release_smoke.py ./niimath

# The -stc FFT primitive is validated against a naive long-double DFT at every transform length
# it can produce. It needs its own compile (it #includes stc.c to reach the static kernel), which
# is the only reason it is a separate target rather than part of release_smoke.py. Skipped
# automatically when -stc is not in this build, so STC=0 / non-Apple-Silicon still runs `make test`.
# -skullstrip's surface primitives in closed form: icosphere topology and winding,
# Euler characteristic, adjacency invariants, analytic sphere area/volume convergence,
# exact cube rasterisation, and the triangle-intersection cases. No AFNI dependency, and
# it compiles away when the feature is off, so SKULLSTRIP=0 still runs `make test`.
skullstrip-test:
ifneq ($(SKULLSTRIPFLAGS),)
	@$(CNAME) -O2 -std=gnu99 -I. -DHAVE_ZLIB -o skullstrip_selftest ../src/test_skullstrip_mesh.c skullstrip.c nifti_io.c -lz -lm && ./skullstrip_selftest > /dev/null && echo "  -skullstrip: surface primitive selftest OK" && rm -f skullstrip_selftest
endif

stc-test:
ifneq ($(STCFLAGS),)
	@$(CNAME) -O2 -std=gnu99 -I. -o stc_fft_selftest ../test/stc_fft_selftest.c -lm && ./stc_fft_selftest && rm -f stc_fft_selftest
endif

# Standalone C99 unit tests for the strict-FP minccalc expression engine (calc_expr.c).
# Skipped cleanly when CALC=0 so `CALC=0 make test` succeeds.
calc-test: $(CALCOBJS)
ifneq ($(CALCFLAGS),)
	@$(CNAME) -std=gnu99 $(CFLAGS) -I. $(CALC_STRICT_FP) -o calc_selftest ../test/calc_selftest.c calc_expr.o -lm && ./calc_selftest && rm -f calc_selftest
endif

clean:
	rm -f niimath niimath-noomp \
	      allineate.o powell_newuoa.o coreg_fast.o reface.o qwarp.o \
	      al_wasm.o pn_wasm.o cf_wasm.o rf_wasm.o \
	      romeo*.o rm_wasm.o \
	      calc_expr*.o calc_expr*.d .calc_expr_obj_flags* calc_selftest \
	      allineate.d powell_newuoa.d coreg_fast.d reface.d qwarp.d romeo.d \
	      .al_obj_flags .romeo_obj_flags \
	      stc_fft_selftest skullstrip_selftest

# The prebuilt registration objects are compiled with flags that depend on command-line
# toggles (OMP=0, GPL=1, CNAME and its version, feature flags), but make keys rebuilds on source timestamps
# only. Without a flag dependency, `make` then `make OMP=0` reuses the OpenMP-compiled objects
# and the link FAILS (unresolved __kmpc_*/omp_* in allineate.o). Fix: a flag-signature stamp.
# `.al_obj_flags` is regenerated every build but only its CONTENTS change (and thus its mtime)
# when the signature changes, so the three .o rebuild exactly when — and only when — the
# object-affecting flags change. No `make -B` needed.
AL_OBJ_SIG := $(CNAME)|$(shell $(CNAME) --version 2>/dev/null | head -1)|$(CFLAGS)|$(AFLAGS)
.PHONY: force_al_flags
force_al_flags: ;
.al_obj_flags: force_al_flags
	@printf '%s' '$(AL_OBJ_SIG)' | cmp -s - $@ 2>/dev/null || printf '%s' '$(AL_OBJ_SIG)' > $@

# -MMD -MP emits a .d file listing every header each object actually includes (nifti_io.h,
# mat44/nifti_image definitions, core32.h, ...), so a changed struct ABI rebuilds the object
# — the manual `.h` prerequisites below only cover the direct headers. The .d files are
# -included at the bottom of this Makefile. Combined with the .al_obj_flags stamp (flag
# changes) this makes the prebuilt objects rebuild on both source/header AND flag changes.
allineate.o: allineate.c allineate.h .al_obj_flags
	$(CNAME) $(CFLAGS) -MMD -MP -c allineate.c -o allineate.o

powell_newuoa.o: powell_newuoa.c .al_obj_flags
	$(CNAME) $(CFLAGS) -MMD -MP -c powell_newuoa.c -o powell_newuoa.o

# Fast SPM/FLIRT-inspired coreg engine (-allineate ... -cost fast/fastcr). Calls
# nifti_smooth_gauss_f32 (generated by core32.c) and the allineate API.
coreg_fast.o: coreg_fast.c coreg_fast.h core32.h allineate.h .al_obj_flags
	$(CNAME) $(CFLAGS) -MMD -MP -c coreg_fast.c -o coreg_fast.o

reface.o: reface.c reface.h core32.h nifti_io.h .al_obj_flags
	$(CNAME) $(CFLAGS) -MMD -MP -c reface.c -o reface.o

# qwarp.o is only linked when QWARP=1 (added to ALOBJS above); the rule is always present.
qwarp.o: qwarp.c qwarp.h core32.h nifti_io.h .al_obj_flags
	$(CNAME) $(CFLAGS) -MMD -MP -c qwarp.c -o qwarp.o

# NOTE: the non-default targets below (debug/verbose/ubsan/sanitize/static/native-noomp) each
# build their OWN romeo_*.o rather than romeo.o. Writing to romeo.o would clobber the release
# object with e.g. UBSan-instrumented code, and `make all` would then find it NEWER than romeo.c
# with an unchanged flag stamp, skip the rebuild, and fail to link on __ubsan_handle_*.
#
# romeo.o has its OWN flag signature: it must rebuild when CNAME, the optimisation/debug/
# sanitizer flags, OMP or ROMEO change even in an AL=0 build (where .al_obj_flags is unused).
# ROMEO_STRICT_FP is appended AFTER $(CFLAGS) so -fno-fast-math wins over the repository-wide
# -ffast-math; that is the whole point of the separate object.
ROMEO_OBJ_SIG := $(CNAME)|$(CFLAGS)|$(ROMEOFLAGS)|$(ROMEO_STRICT_FP)
.PHONY: force_romeo_flags
force_romeo_flags: ;
.romeo_obj_flags: force_romeo_flags
	@printf '%s' '$(ROMEO_OBJ_SIG)' | cmp -s - $@ 2>/dev/null || printf '%s' '$(ROMEO_OBJ_SIG)' > $@

romeo.o: romeo.c romeo.h core.h nifti_io.h .romeo_obj_flags
	$(CNAME) $(CFLAGS) $(ROMEOFLAGS) $(ROMEO_STRICT_FP) -MMD -MP -c romeo.c -o romeo.o

# calc_expr.o follows the same strict-FP prebuilt-object rule as romeo.o: non-default targets
# below emit distinct calc_expr_*.o objects and NEVER overwrite calc_expr.o. Its own flag
# signature includes compiler version, CFLAGS, CALCFLAGS and CALC_STRICT_FP, and CALC_STRICT_FP
# is appended AFTER $(CFLAGS) so -fno-fast-math wins over whole-program -ffast-math.
CALC_OBJ_SIG := $(CNAME)|$(shell $(CNAME) --version 2>/dev/null | head -1)|$(CFLAGS)|$(CALCFLAGS)|$(CALC_STRICT_FP)
.PHONY: force_calc_flags
force_calc_flags: ;
.calc_expr_obj_flags: force_calc_flags
	@printf '%s' '$(CALC_OBJ_SIG)' | cmp -s - $@ 2>/dev/null || printf '%s' '$(CALC_OBJ_SIG)' > $@

calc_expr.o: calc_expr.c calc_expr.h .calc_expr_obj_flags
	$(CNAME) $(CFLAGS) $(CALCFLAGS) $(CALC_STRICT_FP) -MMD -MP -c calc_expr.c -o calc_expr.o

# Auto-generated header dependencies for the prebuilt objects (from -MMD).
-include allineate.d powell_newuoa.d coreg_fast.d reface.d qwarp.d romeo.d calc_expr.d

#allineate source files for non-default targets (compiled directly, not as separate .o)
ALSRC=
ifneq "$(AL)" "0"
# qwarp.c ($(QWARP_SRC)) is appended when QWARP=1, matching ALOBJS's qwarp.o — both the object
# and direct-source inventories derive from the same QWARP conditional so QWARP=1 links on every target.
ALSRC= allineate.c powell_newuoa.c coreg_fast.c reface.c $(QWARP_SRC)
endif

# True single-threaded release build for native performance comparisons. This compiles the same
# feature inventory and fast-math policy as `all`, but omits all OpenMP compile/link settings and
# emits a separate artifact so benchmarking it never overwrites the normal OpenMP binary.
.PHONY: native-noomp
native-noomp:
	$(if $(ROMEOOBJS),$(CNAME) $(filter-out $(OMPFLAGS),$(CFLAGS)) $(ROMEOFLAGS) $(ROMEO_STRICT_FP) -c romeo.c -o romeo_noomp.o)
	$(if $(CALCOBJS),$(CNAME) $(filter-out $(OMPFLAGS),$(CFLAGS)) $(CALCFLAGS) $(CALC_STRICT_FP) -c calc_expr.c -o calc_expr_noomp.o)
	$(CNAME) $(filter-out $(OMPFLAGS),$(CFLAGS)) $(ROMEOFLAGS) $(ROMEOOBJS:romeo.o=romeo_noomp.o) $(CALCFLAGS) $(CALCSRC) $(CALCOBJS:calc_expr.o=calc_expr_noomp.o) $(TFILES) $(DTFLAGS) $(QCFLAGS) $(MEDICFLAGS) $(MOCOFLAGS) $(STCFLAGS) $(FMAPFLAGS) $(N4FLAGS) $(SKULLSTRIPFLAGS) $(REFILLFLAGS) $(BWFLAGS) $(GPL_SRCS) $(GFILES) $(AFLAGS) $(ALSRC) $(MFLAGS) $(UFLAGS) $(UFLAGS64) $(ZFLAGS) $(ZSTDFLAGS) $(ZSTDLIB) $(filter-out $(OMPLINK),$(LDFLAGS)) $(BMPFLAGS) -flto -o niimath-noomp

#issue30: static build
static:
	$(if $(ROMEOOBJS),gcc -O3 -static -std=gnu99 $(ROMEOFLAGS) $(ROMEO_STRICT_FP) $(OMPFLAGS) -c romeo.c -o romeo_static.o)
	$(if $(CALCOBJS),gcc -O3 -static -std=gnu99 $(CALCFLAGS) $(CALC_STRICT_FP) $(OMPFLAGS) -c calc_expr.c -o calc_expr_static.o)
	gcc -O3 -static -std=gnu99 $(ROMEOFLAGS) $(ROMEOOBJS:romeo.o=romeo_static.o) $(CALCFLAGS) $(CALCSRC) $(CALCOBJS:calc_expr.o=calc_expr_static.o) $(TFILES) $(DTFLAGS) $(QCFLAGS) $(MEDICFLAGS) $(MOCOFLAGS) $(STCFLAGS) $(FMAPFLAGS) $(N4FLAGS) $(SKULLSTRIPFLAGS) $(REFILLFLAGS) $(BWFLAGS) $(GPL_SRCS) $(GFILES) $(MFLAGS) $(AFLAGS) $(AFASTMATH) $(OMPFLAGS) $(ALSRC) $(UFLAGS) $(UFLAGS64) $(ZFLAGS) $(ZSTDFLAGS) $(ZSTDLIB) $(OMPLINK) $(LDFLAGS) -flto -o niimath

# tiny: terminal executable to emulate WASM (no OpenMP)
tiny:
	$(CNAME) -O3 -ffunction-sections -fdata-sections -DFORCE_INT32_MAX $(AFASTMATH) $(MFLAGS) $(UFLAGS) $(LDFLAGS) $(ZFLAGS) $(BMPFLAGS) -o niimath

# tiny without nii2mesh (no OpenMP)
nano:
	$(CNAME) -O3 -ffunction-sections -fdata-sections $(AFASTMATH) $(UFLAGS) $(LDFLAGS) -o niimath

debug: CFLAGS   = -O0 -ffunction-sections -fdata-sections
debug:
	$(if $(ROMEOOBJS),$(CNAME) $(CFLAGS) $(OMPFLAGS) $(ROMEOFLAGS) $(ROMEO_STRICT_FP) -c romeo.c -o romeo_dbg.o)
	$(if $(CALCOBJS),$(CNAME) $(CFLAGS) $(OMPFLAGS) $(CALCFLAGS) $(CALC_STRICT_FP) -c calc_expr.c -o calc_expr_dbg.o)
	$(CNAME) $(CFLAGS) $(ROMEOFLAGS) $(ROMEOOBJS:romeo.o=romeo_dbg.o) $(CALCFLAGS) $(CALCSRC) $(CALCOBJS:calc_expr.o=calc_expr_dbg.o) $(TFILES) $(DTFLAGS) $(QCFLAGS) $(MEDICFLAGS) $(MOCOFLAGS) $(STCFLAGS) $(FMAPFLAGS) $(N4FLAGS) $(SKULLSTRIPFLAGS) $(REFILLFLAGS) $(BWFLAGS) $(GPL_SRCS) $(GFILES) $(MFLAGS) $(AFLAGS) $(OMPFLAGS) $(ALSRC) $(BMPFLAGS) $(UFLAGS) $(UFLAGS64) $(ZFLAGS) $(ZSTDFLAGS) $(ZSTDLIB) $(OMPLINK) $(LDFLAGS) -o niimath

verbose:
	$(if $(ROMEOOBJS),$(CNAME) -O0 -Wall -Wextra -Wno-sign-compare $(OMPFLAGS) $(ROMEOFLAGS) $(ROMEO_STRICT_FP) -c romeo.c -o romeo_verb.o)
	$(if $(CALCOBJS),$(CNAME) -O0 -Wall -Wextra -Wno-sign-compare $(OMPFLAGS) $(CALCFLAGS) $(CALC_STRICT_FP) -c calc_expr.c -o calc_expr_verbose.o)
	$(CNAME) -O0 -Wall -Wextra -Wno-sign-compare $(ROMEOFLAGS) $(ROMEOOBJS:romeo.o=romeo_verb.o) $(CALCFLAGS) $(CALCSRC) $(CALCOBJS:calc_expr.o=calc_expr_verbose.o) $(TFILES) $(DTFLAGS) $(QCFLAGS) $(MEDICFLAGS) $(MOCOFLAGS) $(STCFLAGS) $(FMAPFLAGS) $(N4FLAGS) $(SKULLSTRIPFLAGS) $(REFILLFLAGS) $(BWFLAGS) $(GPL_SRCS) $(GFILES) $(MFLAGS) $(AFLAGS) $(OMPFLAGS) $(ALSRC) $(UFLAGS) $(UFLAGS64) $(ZFLAGS) $(ZSTDFLAGS) $(ZSTDLIB) $(OMPLINK) $(LDFLAGS) $(BMPFLAGS) -o niimath

# Lightweight undefined-behavior diagnostics. Unlike the Apple-Clang ASan target below,
# UBSan is safe with Homebrew libomp on Apple Silicon and retains the normal OpenMP paths.
ubsan:
	$(if $(ROMEOOBJS),$(CNAME) -O1 -g -Wno-deprecated -fsanitize=undefined -fno-sanitize-recover=undefined -fno-omit-frame-pointer $(OMPFLAGS) $(ROMEOFLAGS) $(ROMEO_STRICT_FP) -c romeo.c -o romeo_ubsan.o)
	$(if $(CALCOBJS),$(CNAME) -O1 -g -Wno-deprecated -fsanitize=undefined -fno-sanitize-recover=undefined -fno-omit-frame-pointer $(OMPFLAGS) $(CALCFLAGS) $(CALC_STRICT_FP) -c calc_expr.c -o calc_expr_ubsan.o)
	$(CNAME) -O1 -g -Wno-deprecated -fsanitize=undefined -fno-sanitize-recover=undefined -fno-omit-frame-pointer $(ROMEOFLAGS) $(ROMEOOBJS:romeo.o=romeo_ubsan.o) $(CALCFLAGS) $(CALCSRC) $(CALCOBJS:calc_expr.o=calc_expr_ubsan.o) $(TFILES) $(DTFLAGS) $(QCFLAGS) $(MEDICFLAGS) $(MOCOFLAGS) $(STCFLAGS) $(FMAPFLAGS) $(N4FLAGS) $(SKULLSTRIPFLAGS) $(REFILLFLAGS) $(BWFLAGS) $(GPL_SRCS) $(GFILES) $(MFLAGS) $(AFLAGS) $(OMPFLAGS) $(ALSRC) $(UFLAGS) $(UFLAGS64) $(ZFLAGS) $(ZSTDFLAGS) $(ZSTDLIB) $(OMPLINK) $(LDFLAGS) $(BMPFLAGS) -o niimath

# sanitize checks memory errors - similar to tiny/wasm
# on MacOS consider: export MallocNanoZone=0
# macOS note: ASan here is very slow on real-size images (allineate's scattered 3D
# interpolation thrashes ASan shadow memory — >100x, not specific to these flags;
# OMP=0 and MallocNanoZone=0 do not help). For memory validation use a small image
# (the 64^3 CI fixture runs clean in <1s) plus `leaks`; full-size ASan is impractical.
# macOS/Apple-Clang note: OpenMP is intentionally OMITTED here. Apple Clang + Homebrew
# libomp + -fsanitize=address deadlocks at OpenMP runtime init (even a trivial parallel
# region hangs; OMP_NUM_THREADS=1 does NOT help — the deadlock is at libomp load). Dropping
# the OpenMP flags makes every `#pragma omp` a no-op, so ASan runs serial with no deadlock.
# LeakSanitizer is unavailable on Apple Silicon macOS: for leaks use a normal (non-ASan)
# build with `MallocNanoZone=0 leaks --atExit -- ./niimath ...`. For ASan+OpenMP together,
# build a separate target with Homebrew LLVM clang (/opt/homebrew/opt/llvm/bin/clang).
# Run with: MallocNanoZone=0 make sanitize
sanitize:
	$(if $(ROMEOOBJS),$(CNAME) -O1 -g -Wno-deprecated -fsanitize=address -fno-omit-frame-pointer $(ROMEOFLAGS) $(ROMEO_STRICT_FP) -c romeo.c -o romeo_asan.o)
	$(if $(CALCOBJS),$(CNAME) -O1 -g -Wno-deprecated -fsanitize=address -fno-omit-frame-pointer $(CALCFLAGS) $(CALC_STRICT_FP) -c calc_expr.c -o calc_expr_asan.o)
	$(CNAME) -O1 -g -Wno-deprecated -fsanitize=address -fno-omit-frame-pointer $(ROMEOFLAGS) $(ROMEOOBJS:romeo.o=romeo_asan.o) $(CALCFLAGS) $(CALCSRC) $(CALCOBJS:calc_expr.o=calc_expr_asan.o) $(TFILES) $(DTFLAGS) $(QCFLAGS) $(MEDICFLAGS) $(MOCOFLAGS) $(STCFLAGS) $(FMAPFLAGS) $(N4FLAGS) $(SKULLSTRIPFLAGS) $(REFILLFLAGS) $(BWFLAGS) $(GPL_SRCS) $(GFILES) $(MFLAGS) $(AFLAGS) $(ALSRC) $(UFLAGS) $(UFLAGS64) $(ZFLAGS) $(ZSTDFLAGS) $(ZSTDLIB) $(LDFLAGS) $(BMPFLAGS) -o niimath

# WASM build. The default (BSD) target is minimal. With GPL=1 it additionally links
# allineate (-deface/-allineate) and the spm_coreg module (-spm_coreg/-spm_deface,
# GPL-2) — both via $(WASM_AL)/$(GPL_SRCS), empty unless GPL=1. allineate.c/
# powell_newuoa.c are pre-built (wasm_al_objs) WITH -ffast-math to match the native
# build: that reassociation is load-bearing for the registration cost reduction —
# WITHOUT it the optimizer converges to a worse local minimum in WASM (verified:
# -deface masked 37% vs 60% native; fast-math restores 60%). As of the whole-program
# fast-math decision the MAIN wasm link line also compiles -ffast-math -fno-finite-math-only
# (matching Make/CMake/notarize), so every wasm TU — core ops, the GPL spm_coreg module, and
# the pre-built allineate objects — shares one FP contract; the pre-built objects remain (the
# link consumes al_wasm.o/pn_wasm.o/cf_wasm.o, not the .c). Every OpenMP construct in those
# files is #ifdef _OPENMP-guarded and _OPENMP is never set here, so the scalar fallbacks compile.
# STACK_SIZE is raised from emcc's 64 KB default because the GPL cost function keeps a
# 256x256 joint histogram (double H[65536] = 512 KB) on the stack (cost.c); the default
# overflows into a RuntimeError. Harmless for non-GPL builds (just reserves more).
# Pre-build allineate + powell with -ffast-math (matches the native allineate.o/
# powell_newuoa.o). Load-bearing: the cost-reduction reassociation it enables is what
# makes the WASM registration converge to the same optimum as native.
# The ROMEO object is compiled STRICT-FP even in WASM: unlike allineate (whose cost reduction
# NEEDS the fast-math reassociation to converge), ROMEO's fidelity depends on the exact bit
# pattern of every weight. Per-object FP policies coexist in one link.
WASM_ROMEO=
WASM_ROMEO_PREREQ=
ifneq "$(ROMEO)" "0"
    WASM_ROMEO= $(ROMEOFLAGS) rm_wasm.o
    WASM_ROMEO_PREREQ= wasm_romeo_obj
endif

wasm_romeo_obj:
	emcc -O3 $(ROMEO_STRICT_FP) -DEMSCRIPTEN -DFORCE_INT32_MAX $(ROMEOFLAGS) -c romeo.c -o rm_wasm.o

# The calc_expr object is compiled STRICT-FP even in WASM: expression evaluation requires
# exact IEEE-754 NaN/Inf, division-by-zero, signed-zero, and comparison semantics.
# wasm-mt overrides WASM_CALC_OBJ=calc_expr_wasm_mt.o so pthread objects never clobber
# calc_expr_wasm.o (or native calc_expr.o).
WASM_CALC_OBJ ?= calc_expr_wasm.o
WASM_CALC=
WASM_CALC_PREREQ=
ifneq "$(CALC)" "0"
    WASM_CALC= $(CALCFLAGS) $(CALCSRC) $(WASM_CALC_OBJ)
    WASM_CALC_PREREQ= wasm_calc_obj
endif

.PHONY: wasm_calc_obj
wasm_calc_obj:
	emcc -O3 $(CALC_STRICT_FP) -DEMSCRIPTEN -DFORCE_INT32_MAX $(CALCFLAGS) -c calc_expr.c -o $(WASM_CALC_OBJ)

wasm_al_objs:
	emcc -O3 -ffast-math -fno-finite-math-only -DEMSCRIPTEN $(AFLAGS) -c allineate.c -o al_wasm.o
	emcc -O3 -ffast-math -fno-finite-math-only -DEMSCRIPTEN -c powell_newuoa.c -o pn_wasm.o
	emcc -O3 -ffast-math -fno-finite-math-only -DEMSCRIPTEN $(AFLAGS) -c coreg_fast.c -o cf_wasm.o
	emcc -O3 -ffast-math -fno-finite-math-only -DEMSCRIPTEN -c reface.c -o rf_wasm.o

# WASM_OUT names the emitted ES6 module (emcc derives the sibling .wasm from it).
# Default is the BSD ../js/src/niimath.js; the GPL build overrides it to
# niimath-gpl.js (see the makeWasmGpl npm script) so the two binaries can ship side
# by side under separate package.json exports.
WASM_OUT= ../js/src/niimath.js

# FS and ENV let pipeline drivers stage nested paths, list side outputs and set FSLOUTPUTTYPE per call
# (libc copies ENV in its startup constructors: set it in the module's preRun, one module per call).
wasm: $(WASM_AL_PREREQ) $(WASM_ROMEO_PREREQ) $(WASM_CALC_PREREQ)
	emcc -O3 -ffast-math -fno-finite-math-only -DEMSCRIPTEN -DFORCE_INT32_MAX $(MFLAGS) $(GFILES) $(DT_WASM) $(QC_WASM) $(MEDIC_WASM) $(MOCO_WASM) $(STC_WASM) $(FMAP_WASM) $(N4_WASM) $(WASM_AL) $(WASM_ROMEO) $(WASM_CALC) $(GPL_SRCS) $(UFLAGS) $(BMPFLAGS) $(WASM_ZLIB) -s STACK_SIZE=4194304 -s EXPORTED_RUNTIME_METHODS='["callMain", "ccall", "cwrap", "FS", "ENV", "FS_createDataFile", "FS_readFile", "FS_unlink", "allocateUTF8", "getValue", "stringToUTF8", "setValue"]' -s ALLOW_MEMORY_GROWTH=1 -s WASM=1 -s EXPORT_ES6=1 -s MODULARIZE=1 -s EXPORTED_FUNCTIONS='["_main", "_malloc", "_free"]' -s INVOKE_RUN=0 $(WASM_MT_LD) -o $(WASM_OUT)
	# hint: consider further optimizations:
	#   wasm-opt -O3 -o output.wasm niimath.wasm; rm niimath.wasm; mv output.wasm niimath.wasm

# Threaded (OpenMP) WASM for cross-origin-isolated pages; the npm loader picks it when
# self.crossOriginIsolated, else niimath.js. EMCC_CFLAGS reaches every emcc call, so the
# prebuilt al/pn/cf/rf/rm/calc_expr objects get -pthread too. The pool formula must match the cap in
# niimath.c main(): a team larger than the pool deadlocks.
WASM_MT_LD=
wasm-mt:
	EMCC_CFLAGS="-fopenmp -pthread" $(MAKE) wasm WASM_OUT=../js/src/niimath-mt.js WASM_CALC_OBJ=calc_expr_wasm_mt.o WASM_MT_LD="-s PTHREAD_POOL_SIZE='Math.min(8,navigator.hardwareConcurrency)' -s MAXIMUM_MEMORY=4GB -Wno-pthreads-mem-growth"

#WASM callMain details https://youtu.be/c8hZFtl8EuQ?si=NpAMjf7ka5XtsiYw

# ============================================================================
# WASI-C reactor backend (zlib-free reactor; import surface pinned in js/src/wasi/import-manifest.json)
# ----------------------------------------------------------------------------
# A lean, zlib-free, single-threaded WASI reactor of the computational BSD feature set
# (core math, allineate/deface, dtifit, QC, conform). NO zlib/zstd/mesh/bmp/
# gpl/openmp: NIfTI gzip is done host-side (CompressionStream), so the module only sees raw
# .nii bytes. Built with `zig cc` because Zig bundles a complete wasi-libc sysroot + reactor
# linking — no separate wasi-sdk install is required. All file I/O flows through wasi-libc
# stdio, which the host services via 15 WASI Preview-1 imports over an in-memory VFS
# (js/src/wasi). niimath.c is compiled with -Dmain=niimath_entry so wasi_shim.c can own the
# reactor entry (nii_run) without editing niimath.c. Whole-program -ffast-math matches native
# (load-bearing for the registration golden — see the `wasm:` note above).
WASI_CC= zig cc -target wasm32-wasi
# -msimd128: lets clang auto-vectorize the contiguous Gaussian blur_row loops in coreFLT.c.
# Verified to preserve allineate registration
# quality (corr) and keep -deface byte-stable in conformance; every JS runtime (Bun/Node/Chromium)
# has shipped wasm SIMD since 2021. ~+11% wasm size for a large filter speedup.
WASI_CFLAGS= -O3 -flto -ffast-math -fno-finite-math-only -msimd128 -DFORCE_INT32_MAX -DNII_WASI -DFSLSTYLE -DREJECT_COMPLEX -DHAVE_CONFORM -DHAVE_64BITS -DHAVE_ALLINEATE -DHAVE_TENSOR -DHAVE_DTIFIT -DHAVE_QC
# Scoped compute sources. niimath.c is compiled separately (with -Dmain=niimath_entry).
WASI_SRCS= core.c core32.c core64.c nifti_io.c conform.c unifize.c tensor.c dtifit.c qc.c allineate.c powell_newuoa.c coreg_fast.c reface.c wasi_shim.c
# ROMEO is compiled separately (strict FP) and linked as an object; see wasm_romeo_obj.
WASI_ROMEO=
WASI_ROMEO_OBJ=
ifneq "$(ROMEO)" "0"
    WASI_ROMEO= $(ROMEOFLAGS)
    WASI_ROMEO_OBJ= romeo_wasi.o
endif
WASI_EXPORTS= -Wl,--export=nii_run -Wl,--export=malloc -Wl,--export=free -Wl,--export=_initialize -Wl,--export-memory
WASI_OUT= ../js/src/niimath-wasi.wasm

# Verify the WASI toolchain; print actionable install instructions, never auto-download.
wasi-toolcheck:
	@command -v zig >/dev/null 2>&1 || { echo "ERROR: 'zig' not found. The WASI-C backend needs Zig >= 0.16 (bundles wasi-libc)."; echo "  Install: brew install zig   (or https://ziglang.org/download/)"; exit 1; }
	@echo "WASI toolchain OK: zig $$(zig version)"

wasm-wasi: wasi-toolcheck
	$(if $(WASI_ROMEO_OBJ),$(WASI_CC) $(WASI_CFLAGS) $(ROMEO_STRICT_FP) $(ROMEOFLAGS) -c romeo.c -o $(WASI_ROMEO_OBJ))
	$(WASI_CC) $(WASI_CFLAGS) $(WASI_ROMEO) -Dmain=niimath_entry -c niimath.c -o niimath_wasi.o
	$(WASI_CC) $(WASI_CFLAGS) $(WASI_ROMEO) -mexec-model=reactor $(WASI_EXPORTS) -Wl,--gc-sections -Wl,--strip-all niimath_wasi.o $(WASI_SRCS) $(WASI_ROMEO_OBJ) -lm -o $(WASI_OUT)
	@rm -f niimath_wasi.o $(WASI_ROMEO_OBJ)
	@# Optional post-parity size pass (Binaryen). Skipped with a hint if wasm-opt is absent, so a
	@# plain checkout still builds. -all enables the wasm features the reactor uses (bulk-memory,
	@# sign-ext, etc.); re-run conformance after a toolchain bump to re-confirm parity.
	@command -v wasm-opt >/dev/null 2>&1 && { wasm-opt -all -O3 --strip-debug $(WASI_OUT) -o $(WASI_OUT).opt && mv $(WASI_OUT).opt $(WASI_OUT) && echo "wasm-opt applied"; } || echo "wasm-opt not found (brew install binaryen) — shipping un-optimized reactor"
	@echo "built $(WASI_OUT) ($$(wc -c < $(WASI_OUT)) bytes)"
	@[ -f ../js/src/wasi/check-imports.mjs ] && node ../js/src/wasi/check-imports.mjs $(WASI_OUT) ../js/src/wasi/import-manifest.json || echo "(WASI import-surface check skipped: js/src/wasi/check-imports.mjs not present)"

# Feature-matched, zlib-free Emscripten build that RETAINS emscripten glue/MEMFS so the
# benchmark isolates runtime+FS overhead (WASI VFS vs MEMFS) at an identical feature set and
# host-side gzip path. Same scoped sources/defines as wasm-wasi; NO -sUSE_ZLIB (raw bytes only).
EMCC_CORE_OUT= ../js/src/niimath-emcc-core.js
wasm-emcc-core:
	$(if $(ROMEOOBJS),emcc -O3 $(ROMEO_STRICT_FP) -DEMSCRIPTEN -DFORCE_INT32_MAX $(ROMEOFLAGS) -c romeo.c -o romeo_emcc.o)
	emcc -O3 -flto -ffast-math -fno-finite-math-only -msimd128 -DEMSCRIPTEN -DFORCE_INT32_MAX -DFSLSTYLE -DREJECT_COMPLEX -DHAVE_CONFORM -DHAVE_64BITS -DHAVE_ALLINEATE -DHAVE_TENSOR -DHAVE_DTIFIT -DHAVE_QC $(ROMEOFLAGS) \
	  niimath.c core.c core32.c core64.c nifti_io.c conform.c unifize.c tensor.c dtifit.c qc.c allineate.c powell_newuoa.c coreg_fast.c reface.c $(if $(ROMEOOBJS),romeo_emcc.o) \
	  -s STACK_SIZE=4194304 -s ALLOW_MEMORY_GROWTH=1 -s WASM=1 -s EXPORT_ES6=1 -s MODULARIZE=1 \
	  -s EXPORTED_RUNTIME_METHODS='["callMain","ccall","cwrap","FS_createDataFile","FS_readFile","FS_unlink","stringToUTF8","getValue","setValue"]' \
	  -s EXPORTED_FUNCTIONS='["_main","_malloc","_free"]' -s INVOKE_RUN=0 -o $(EMCC_CORE_OUT)
	@echo "built $(EMCC_CORE_OUT)"
