cmake_minimum_required(VERSION 3.16)

project(console C)

# Option Choose whether to use static runtime
include(ucm.cmake)
option(USE_STATIC_RUNTIME "Use static runtime" ON)
if(USE_STATIC_RUNTIME)
    ucm_set_runtime(STATIC)
else()
    ucm_set_runtime(DYNAMIC)
endif()

# Basic CMake build settings
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE "Release" CACHE STRING
        "Choose the type of build, options are: Debug Release RelWithDebInfo MinSizeRel." FORCE)
    set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS "Debug;Release;RelWithDebInfo;MinSizeRel")
endif()

#emulate fslmaths behavior, add pigz support
option(FSLSTYLE "FSL behavior, pigz support" ON)
if(FSLSTYLE)
   ADD_DEFINITIONS(-DFSLSTYLE)
   ADD_DEFINITIONS(-DPIGZ)
   ADD_DEFINITIONS(-DREJECT_COMPLEX)
endif()

if(NOT BUILD_FLAVOR)
    set(BUILD_FLAVOR "all" CACHE STRING
        "Choose the flavor of build, options are: all tiny nano." FORCE)
    set_property(CACHE BUILD_FLAVOR PROPERTY STRINGS  "all;tiny;nano")
endif()

# A 32-bit address space cannot hold a >INT_MAX scalar image. Keep CMake builds aligned with
# wasm/WASI and the Makefile tiny target; BUILD_FLAVOR=tiny intentionally emulates that limit even
# on a 64-bit development host.
if(CMAKE_SIZEOF_VOID_P EQUAL 4 OR BUILD_FLAVOR STREQUAL "tiny")
    ADD_DEFINITIONS(-DFORCE_INT32_MAX)
endif()

# Reject the explicit unsupported request instead of silently ignoring the option.
if(ENABLE_SKULLSTRIP AND (CMAKE_SIZEOF_VOID_P EQUAL 4 OR NOT BUILD_FLAVOR STREQUAL "all"))
    message(FATAL_ERROR "ENABLE_SKULLSTRIP=ON requires a 64-bit native BUILD_FLAVOR=all build.")
endif()
if(ENABLE_SKULLSTRIP AND (EMSCRIPTEN OR CMAKE_SYSTEM_NAME STREQUAL "Emscripten"))
    message(FATAL_ERROR "ENABLE_SKULLSTRIP=ON is not supported for WebAssembly targets.")
endif()
if(ENABLE_REFILL AND (EMSCRIPTEN OR CMAKE_SYSTEM_NAME STREQUAL "Emscripten" OR NOT BUILD_FLAVOR STREQUAL "all"))
    message(FATAL_ERROR "ENABLE_REFILL=ON requires a native BUILD_FLAVOR=all build (not WebAssembly).")
endif()
# ...and the DEFAULT is ON only where the feature can actually run: a 32-bit "all" build would

# ENABLE_QWARP is only meaningful for the full "all" flavor (tiny/nano omit the allineate engine
# qwarp depends on). Reject the explicit unsupported combination rather than silently dropping the
# feature — the tiny branch never declares the option, so -DENABLE_QWARP=ON would otherwise be an
# unused-cli variable (and the top-level SuperBuild suppresses that warning).
if(ENABLE_QWARP AND NOT BUILD_FLAVOR STREQUAL "all")
    message(FATAL_ERROR "ENABLE_QWARP=ON requires BUILD_FLAVOR=all (tiny/nano omit the allineate engine qwarp depends on).")
endif()

if(${BUILD_FLAVOR} STREQUAL "all")
    ADD_DEFINITIONS(-DHAVE_64BITS)
    set(ADDITIONAL_SRCS core64.c)
    ADD_DEFINITIONS(-DHAVE_FORMATS)
    set(ADDITIONAL_SRCS ${ADDITIONAL_SRCS} base64.c)
    ADD_DEFINITIONS(-DHAVE_TENSOR)
    set(ADDITIONAL_SRCS ${ADDITIONAL_SRCS} tensor.c)
    ADD_DEFINITIONS(-DHAVE_DTIFIT)
    set(ADDITIONAL_SRCS ${ADDITIONAL_SRCS} dtifit.c)
    option(ENABLE_QC "Enable anatomical QC metrics (--qc)" ON)
    if(ENABLE_QC)
        ADD_DEFINITIONS(-DHAVE_QC)
        set(ADDITIONAL_SRCS ${ADDITIONAL_SRCS} qc.c)
    endif()
    # ROMEO phase unwrapping (-romeo). romeo.c MUST be compiled strict-FP: the whole program is
    # built -ffast-math below, and reassociation moves ROMEO's 8-bit edge weights across a
    # rescale() bin boundary, which changes the spanning tree and shifts whole regions by 2*pi
    # (measured: 360/797088 weight bytes, 66 voxels off by a full wrap). Per-source FP options
    # survive IPO/LTO because the flag is applied at compile time, before any link-time pass.
    option(ENABLE_ROMEO "Enable ROMEO phase unwrapping (-romeo)" ON)
    if(ENABLE_ROMEO)
        ADD_DEFINITIONS(-DHAVE_ROMEO)
        set(ADDITIONAL_SRCS ${ADDITIONAL_SRCS} romeo.c)
        if(MSVC)
            # MSVC never gets the whole-program fast-math above, but be explicit: /fp:precise
            # forbids the reassociation that would break the weight bins.
            set_source_files_properties(romeo.c PROPERTIES COMPILE_OPTIONS "/fp:precise")
        else()
            set_source_files_properties(romeo.c PROPERTIES
                COMPILE_OPTIONS "-fno-fast-math;-ffp-contract=off")
        endif()
    endif()
    # minccalc-style expression math (--calc, -calc). Clean-room BSD-2-Clause C99 expression
    # engine (calc_expr.c) + NIfTI/CLI driver (calc.c). calc_expr.c MUST be compiled strict-FP:
    # the whole program is built -ffast-math below, and expression evaluation requires exact
    # IEEE-754 NaN/Inf, division-by-zero, signed-zero, and comparison semantics. Per-source FP
    # options survive IPO/LTO because the flag is applied at compile time, before any link pass.
    option(ENABLE_CALC "Enable minccalc-style expression math (--calc / -calc)" ON)
    if(ENABLE_CALC)
        set(NIIMATH_HAVE_CALC TRUE)
        set(ADDITIONAL_SRCS ${ADDITIONAL_SRCS} calc.c calc_expr.c)
        if(MSVC)
            set_source_files_properties(calc_expr.c PROPERTIES COMPILE_OPTIONS "/fp:precise")
        else()
            set_source_files_properties(calc_expr.c PROPERTIES
                COMPILE_OPTIONS "-fno-fast-math;-ffp-contract=off")
        endif()
    endif()
    # MEDIC multi-echo distortion correction (--medic, -unwarp). Requires ROMEO: medic.c calls
    # romeo_unwrap_frame()/romeo_robustmask(). Ordinary FP -- unlike romeo.c nothing here is
    # reassociation-sensitive, so no per-source flags.
    option(ENABLE_MEDIC "Enable MEDIC multi-echo distortion correction (--medic, -unwarp)" ON)
    if(ENABLE_MEDIC AND NOT ENABLE_ROMEO)
        message(FATAL_ERROR "ENABLE_MEDIC=ON requires ENABLE_ROMEO=ON (medic.c calls the ROMEO frame API).")
    endif()
    if(ENABLE_MEDIC)
        ADD_DEFINITIONS(-DHAVE_MEDIC)
        set(ADDITIONAL_SRCS ${ADDITIONAL_SRCS} medic.c)
    endif()

    # MOCO rigid-body motion correction (-moco) and STC slice-time correction (-stc). Clean-room
    # implementations of Cox & Jesmanowicz 1999 (MRM 42:1014-1018) and of AFNI 3dTshift's default
    # Fourier method; 3dvolreg and 3dTshift (MCW; GPL-2 when this was written, CC BY 4.0 since the 2026-05-12 relicense) were used only as black-box oracles.
    # Ordinary FP, so both ride the normal source line (unlike the strict-FP romeo object).
    #
    # Both defaulted ON only for an Apple Silicon target while their numerical behaviour was
    # unproven elsewhere. That gate is now LIFTED: release_smoke.py checks the -stc contract in
    # closed form and -moco against a known whole-voxel shift, AppVeyor runs it on Windows/MSVC,
    # Ubuntu and macOS, and js/tests/temporal.test.ts runs the same checks against the Emscripten
    # bundle -- so every shipped target is validated numerically on every build rather than by
    # assertion.
    option(ENABLE_MOCO "Enable rigid-body motion correction (-moco)" ON)
    if(ENABLE_MOCO)
        ADD_DEFINITIONS(-DHAVE_MOCO)
        set(ADDITIONAL_SRCS ${ADDITIONAL_SRCS} moco.c resample.c confounds.c)
    endif()

    # N4 bias-field correction (-n4, and the --qc intensity pipeline): Apache-2.0 C port of
    # ITK/ANTs N4 in n4/ (see n4/NOTICE; the rest of niimath is BSD-2). Ordinary FP.
    option(ENABLE_N4 "Enable N4 bias-field correction (-n4)" ON)
    if(ENABLE_N4)
        ADD_DEFINITIONS(-DHAVE_N4)
        set(ADDITIONAL_SRCS ${ADDITIONAL_SRCS} n4/n4.c n4/n4_bspline.c n4/n4_fft.c)
    endif()

    # -stc: measured contract in moco_bench's test/stc_reference_manifest.md. See the MOCO note above.
    option(ENABLE_STC "Enable slice-time correction (-stc)" ON)
    if(ENABLE_STC)
        ADD_DEFINITIONS(-DHAVE_STC)
        set(ADDITIONAL_SRCS ${ADDITIONAL_SRCS} stc.c)
    endif()

    # FMAP B0 fieldmap distortion correction (-fugue, -fmapprep). Clean-room emulation of FSL
    # fugue and fsl_prepare_fieldmap; FSL's sources (Oxford non-commercial licence, incompatible
    # with BSD-2) were NOT read -- the executables served only as a black-box oracle. Every
    # measured convention is in fmap_bench's test/fmap_reference_manifest.md. Ordinary FP, so it
    # rides the normal source line (unlike the strict-FP romeo object).
    #
    # -fmapprep additionally needs ROMEO for phase unwrapping and is #ifdef'd out without it;
    # -fugue does NOT, so an ENABLE_ROMEO=OFF build still gets the apply stage. That is why this
    # does not hard-error on the combination the way ENABLE_MEDIC does.
    option(ENABLE_FMAP "Enable B0 fieldmap distortion correction (-fugue, -fmapprep)" ON)
    if(ENABLE_FMAP)
        ADD_DEFINITIONS(-DHAVE_FMAP)
        set(ADDITIONAL_SRCS ${ADDITIONAL_SRCS} fmap.c)
        if(NOT ENABLE_ROMEO)
            message(STATUS "ENABLE_FMAP without ENABLE_ROMEO: -fugue is built, -fmapprep is not")
        endif()
    endif()

    # SKULLSTRIP AFNI-style surface skull stripping (-skullstrip). Normalisation, intensity prep,
    # deformation and touchup are ALL adapted from public-domain AFNI (thd_brainormalize.c,
    # thd_automask.c, SUMA_BrainWrap.c -- the last carries no copyright notice, so it is a
    # non-copyrightable US Government work). The one carve-out is SUMA_3dedge3 (Malandain,
    # GPL-3.0), never reached by our -no_use_edge contract; surface primitives are clean-room.
    # OFF by default pending the native-release gate in skullstrip_plan.md, NOT because of
    # accuracy -- the two weakest images now sit inside the agreement band. NOTE the
    # semantic reuse of the name -- it previously aliased -deface.
    option(ENABLE_SKULLSTRIP "Enable AFNI-style surface skull stripping (-skullstrip)" OFF)
    if(ENABLE_SKULLSTRIP)
        ADD_DEFINITIONS(-DHAVE_SKULLSTRIP)
        set(ADDITIONAL_SRCS ${ADDITIONAL_SRCS} skullstrip.c)
    endif()
    # REFILL dynamic distortion correction (-refill-gefm/-epifm/-centre/-unwarp): port of the MIT
    # MATLAB reference (simon-mri/REFILL-Dynamic-Distortion-Correction). OFF by default until the
    # three-subject validation gate in plan_refill.md is green; needs the ROMEO frame API.
    option(ENABLE_REFILL "Enable REFILL dynamic distortion correction (-refill-*)" OFF)
    if(ENABLE_REFILL AND NOT ENABLE_ROMEO)
        message(FATAL_ERROR "ENABLE_REFILL=ON requires ENABLE_ROMEO=ON (refill.c calls the ROMEO frame API).")
    endif()
    if(ENABLE_REFILL)
        ADD_DEFINITIONS(-DHAVE_REFILL)
        set(ADDITIONAL_SRCS ${ADDITIONAL_SRCS} refill.c)
    endif()
    ADD_DEFINITIONS(-DNII2MESH)
    set(ADDITIONAL_SRCS ${ADDITIONAL_SRCS} bwlabel.c fdr.c meshify.c quadric.c radixsort.c)
    option(ENABLE_QUADRIC2 "Build the half-edge reference simplifier (-mesh -n 1)" OFF)
    if(ENABLE_QUADRIC2)
        ADD_DEFINITIONS(-DHAVE_QUADRIC2)
        set(ADDITIONAL_SRCS ${ADDITIONAL_SRCS} quadric2.c)
    endif()
    option(ENABLE_ALLINEATE "Enable allineate affine registration" ON)
    # Fail explicitly rather than silently ignoring -DENABLE_QWARP=ON when allineate is off
    # (ENABLE_QWARP is declared inside the branch below; read the cache value here).
    if(ENABLE_QWARP AND NOT ENABLE_ALLINEATE)
        message(FATAL_ERROR "ENABLE_QWARP=ON requires ENABLE_ALLINEATE=ON (qwarp uses the allineate/NEWUOA optimizer).")
    endif()
    if(ENABLE_ALLINEATE)
        ADD_DEFINITIONS(-DHAVE_ALLINEATE)
        set(ADDITIONAL_SRCS ${ADDITIONAL_SRCS} allineate.c powell_newuoa.c coreg_fast.c reface.c)
        # fast-math is applied WHOLE-PROGRAM below (non-MSVC), matching the Makefile release
        # build — the registration cost surface must round like the standalone allineate/
        # fslmaths goldens, and scoping it to only these 3 TUs made CMake artifacts diverge
        # numerically from the Make (release) build. See the whole-program block after the
        # compiler branches.
        # Optional -qwarp nonlinear registration (attributed AFNI 3dQwarp port). OFF by default:
        # memory/CPU-heavy, benefits from OpenMP, impractically slow in WASM (matches Makefile QWARP=1).
        option(ENABLE_QWARP "Enable -qwarp nonlinear (deformable) registration" OFF)
        if(ENABLE_QWARP)
            ADD_DEFINITIONS(-DHAVE_QWARP)
            set(ADDITIONAL_SRCS ${ADDITIONAL_SRCS} qwarp.c)
        endif()
    endif()

    # Optional copyleft payload: -spm_coreg/-spm_deface (SPM's spm_coreg, GPL-2-or-later).
    # OFF so default builds stay BSD-2. Sources from the niimath_gpl submodule. Distribute an
    # ENABLE_GPL binary under SPM's own terms, GPL-2 or later. (It was briefly GPL-3, when the
    # payload also carried Exstrom's LGPL-3 bw.c for -bandpass; that op was retired.)
    option(ENABLE_GPL "Enable optional copyleft module (-spm_coreg/-spm_deface); GPL-2-or-later binary" OFF)
    if(ENABLE_GPL)
        if(NOT EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/GPL/spm_coreg.c")
            message(FATAL_ERROR "ENABLE_GPL set but src/GPL is empty — run: git submodule update --init")
        endif()
        ADD_DEFINITIONS(-DHAVE_GPL)
        include_directories(${CMAKE_CURRENT_SOURCE_DIR}/GPL ${CMAKE_CURRENT_SOURCE_DIR})
        # GPL estimate only (returns the rigid transform); reslice uses BSD code.
        set(ADDITIONAL_SRCS ${ADDITIONAL_SRCS}
            GPL/cost.c GPL/hist2.c GPL/loaduint8.c GPL/matrix.c GPL/powell.c
            GPL/smooth.c GPL/spm_coreg.c GPL/spmcoreg_niimath.c)
    endif()

    option(USE_CLASSIC_CUBES "Classic table-only marching cubes instead of Lewiner" OFF)
    if(USE_CLASSIC_CUBES)
        ADD_DEFINITIONS(-DUSE_CLASSIC_CUBES)
        set(ADDITIONAL_SRCS ${ADDITIONAL_SRCS} oldcubes.c)
    else()
        set(ADDITIONAL_SRCS ${ADDITIONAL_SRCS} MarchingCubes.c)
    endif()
elseif(${BUILD_FLAVOR} STREQUAL "tiny")
    ADD_DEFINITIONS(-DNII2MESH)
    set(ADDITIONAL_SRCS bwlabel.c fdr.c meshify.c quadric.c radixsort.c)

    option(USE_CLASSIC_CUBES "Classic table-only marching cubes instead of Lewiner" OFF)
    if(USE_CLASSIC_CUBES)
        ADD_DEFINITIONS(-DUSE_CLASSIC_CUBES)
        set(ADDITIONAL_SRCS ${ADDITIONAL_SRCS} oldcubes.c)
    else()
        set(ADDITIONAL_SRCS ${ADDITIONAL_SRCS} MarchingCubes.c)
    endif()
endif()

# conform/RAS and unifize ship in every Makefile flavor. Bitmap dispatch also uses the RAS helper,
# so keep these common sources outside the flavor branches instead of leaving tiny/nano with an
# enabled -bitmap command that cannot compile.
ADD_DEFINITIONS(-DHAVE_CONFORM)
set(ADDITIONAL_SRCS ${ADDITIONAL_SRCS} conform.c unifize.c)

# One OpenMP switch for every compiler: `cmake -DUSE_OPENMP=OFF ..` builds single-threaded
# (needed for predictable serial diagnostics and Make/CMake parity). Default ON.
option(USE_OPENMP "Build with OpenMP support" ON)

if(${CMAKE_C_COMPILER_ID} STREQUAL "AppleClang")
    add_definitions(-fno-caret-diagnostics)
	set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -Wl,-dead_strip")
elseif(${CMAKE_C_COMPILER_ID} STREQUAL "GNU")
    set(CMAKE_C_STANDARD 11)
elseif(MSVC)
    # using Visual Studio C++
    add_definitions(-D_CRT_SECURE_NO_DEPRECATE)
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} /wd4018")   # '<': signed/unsigned mismatch
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} /wd4244")   # 'initializing': conversion from 'double' to 'int', possible loss of data
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} /wd4267")   # 'initializing': conversion from 'size_t' to 'int', possible loss of data
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} /wd4305")   # 'argument': truncation from 'double' to 'float'
    # MSVC remains single-threaded regardless of USE_OPENMP. Its bundled OpenMP 2.0
    # loop-form parser rejects our canonical `#pragma omp for` loops (C3015). Shared
    # registration TLS is now compiler-portable (`al_thread_local.h` emits
    # `__declspec(thread)` on MSVC, including optional GPL `SC_TLOCAL`), removing
    # the former C2054/C2085 blocker, but
    # re-enabling OpenMP still requires `/openmp:llvm` plus a deliberate plan to ship
    # its libomp runtime DLL with every Windows artifact. Leaving _OPENMP undefined
    # preserves the long-proven, self-contained single-threaded Windows release.
    set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} /STACK:8388608")  # set "Stack Reserve Size" to 8MB (default value is 1MB)
endif()

if(USE_OPENMP AND NOT MSVC AND NOT EMSCRIPTEN AND NOT CMAKE_SYSTEM_NAME STREQUAL "Emscripten")
    if(CMAKE_C_COMPILER_ID STREQUAL "GNU" AND USE_STATIC_RUNTIME)
        execute_process(COMMAND ${CMAKE_C_COMPILER} "--print-file-name=libgomp.a"
                        OUTPUT_VARIABLE OpenMP_gomp_LIBRARY OUTPUT_STRIP_TRAILING_WHITESPACE)
        set(OpenMP_gomp_LIBRARY "${OpenMP_gomp_LIBRARY}" CACHE FILEPATH "Static GNU OpenMP runtime" FORCE)
    endif()
    find_package(OpenMP REQUIRED COMPONENTS C)
endif()

# Whole-program fast-math (non-MSVC), matching the Makefile release build so ALL artifacts
# (Make, CMake, notarize, WASM) share one FP contract. -fno-finite-math-only preserves
# NaN/Inf detection. Registration must round like the standalone allineate/fslmaths goldens;
# validated against the fslmaths canonical suite.
if(NOT MSVC)
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -ffast-math -fno-finite-math-only")
endif()

# Compiler dependent flags
include (CheckCCompilerFlag)
if(UNIX)
    check_c_compiler_flag(-march=armv8-a+crc ARM_CRC)
    if(ARM_CRC)
        set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -march=armv8-a+crc")
    else()
	    check_c_compiler_flag(-msse2 HAS_SSE2)
	    if(HAS_SSE2)
	        set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -msse2 -mfpmath=sse")
	    endif()
    endif()
endif()

set(PROGRAMS niimath)

# Option to build bitmap support (ON by default)
option(BUILD_BMP "Build bitmap output and include filter.c bmp.c" ON)

if(BUILD_BMP)
    message(STATUS "Bitmap support: ON (adding filter.c, bmp.c, spng.c, and -DHAVE_BMP)")
    add_definitions(-DHAVE_BMP)
    set(BMP_SRCS filter.c bmp.c spng.c)
else()
    message(STATUS "Bitmap support: OFF")
    set(BMP_SRCS "")  # empty so appending is safe
endif()

set(NIIMATH_SRCS
    niimath.c
    core.c
    core32.c
    nifti_io.c
    ${ADDITIONAL_SRCS}
    ${BMP_SRCS}
)
add_executable(niimath ${NIIMATH_SRCS})
if(NIIMATH_HAVE_CALC)
    target_compile_definitions(niimath PRIVATE HAVE_CALC)
endif()

if(USE_OPENMP AND NOT MSVC AND NOT EMSCRIPTEN AND NOT CMAKE_SYSTEM_NAME STREQUAL "Emscripten")
    target_link_libraries(niimath OpenMP::OpenMP_C)
    if(CMAKE_C_COMPILER_ID STREQUAL "GNU" AND USE_STATIC_RUNTIME)
        if(MINGW)
            target_link_libraries(niimath "-Wl,-Bstatic,--whole-archive -lwinpthread -Wl,--no-whole-archive")
        else()
            target_link_libraries(niimath ${CMAKE_DL_LIBS})
        endif()
    endif()
endif()

# Default to System zlib for standalone `cmake -S src` builds: there is no bundled
# miniz, and spng.c (bitmap support, on by default) needs zlib's deflate/inflate, so
# the old "Miniz" default failed to link. The SuperBuild overrides this with its
# zlib-ng (release baseline) or Cloudflare zlib via -DZLIB_IMPLEMENTATION + ZLIB_ROOT,
# so release/CI/wheel builds are unaffected. zlib-ng/Cloudflare/Custom all resolve
# through the ZLIB_ROOT + find_package(ZLIB) path below (they install a drop-in zlib).
set(ZLIB_IMPLEMENTATION "System" CACHE STRING "Choose zlib implementation.")
set_property(CACHE ZLIB_IMPLEMENTATION PROPERTY STRINGS  "System;Custom;zlib-ng;Cloudflare")
# There is no bundled miniz; spng.c (bitmap) and nifti gz I/O need a real zlib, so
# reject the legacy "Miniz" value instead of silently producing an unlinkable build.
# (The SuperBuild forwards "Cloudflare" with a ZLIB_ROOT, which the Custom path below
# resolves.) zlib is always linked.
if(${ZLIB_IMPLEMENTATION} STREQUAL "Miniz")
    message(FATAL_ERROR "ZLIB_IMPLEMENTATION=Miniz is not supported (no bundled miniz). Use System (default) or Custom with ZLIB_ROOT.")
endif()
if(NOT ${ZLIB_IMPLEMENTATION} STREQUAL "System")
    set(ZLIB_ROOT ${ZLIB_ROOT} CACHE PATH "Specify custom zlib root directory.")
    if(NOT ZLIB_ROOT)
        message(FATAL_ERROR "ZLIB_ROOT needs to be set to locate custom zlib!")
    endif()
endif()
# On MSVC, prefer the STATIC zlib (zlibstatic.lib) so niimath.exe is
# self-contained. Upstream madler zlib (used on Windows — see
# SuperBuild/External-CLOUDFLARE-ZLIB.cmake) installs BOTH a shared zlib.dll
# and zlibstatic.lib; without this hint find_package(ZLIB) picks the DLL import
# lib, leaving niimath.exe with a runtime dependency on zlib.dll that fails with
# STATUS_DLL_NOT_FOUND (0xC0000135) when spawned outside the build tree.
if(MSVC)
    set(ZLIB_USE_STATIC_LIBS ON)
endif()
find_package(ZLIB REQUIRED)
add_definitions(-DHAVE_ZLIB)
target_include_directories(niimath PRIVATE ${ZLIB_INCLUDE_DIRS})
target_link_libraries(niimath ${ZLIB_LIBRARIES})

if(NOT MSVC)
    # Link math library
    target_link_libraries(niimath m)
endif()

# Zstd compression support (optional, enabled by default if found)
option(ENABLE_ZSTD "Enable zstd (.nii.zst) compression support" ON)
if(ENABLE_ZSTD)
    set(ZSTD_ROOT "" CACHE PATH "Specify custom zstd root directory.")
    if(ZSTD_ROOT)
        find_library(ZSTD_LIBRARIES NAMES libzstd.a zstd_static libzstd_static zstd libzstd
                     PATHS "${ZSTD_ROOT}/lib" "${ZSTD_ROOT}/lib64" NO_DEFAULT_PATH)
        find_path(ZSTD_INCLUDE_DIRS NAMES zstd.h
                  PATHS "${ZSTD_ROOT}/include" NO_DEFAULT_PATH)
        if(ZSTD_LIBRARIES AND ZSTD_INCLUDE_DIRS)
            set(ZSTD_FOUND TRUE)
        endif()
    endif()
    if(NOT ZSTD_FOUND)
        find_package(PkgConfig QUIET)
        if(PkgConfig_FOUND)
            pkg_check_modules(ZSTD QUIET libzstd)
        endif()
    endif()
    if(NOT ZSTD_FOUND)
        find_library(ZSTD_LIBRARIES NAMES libzstd.a zstd_static libzstd_static zstd libzstd)
        find_path(ZSTD_INCLUDE_DIRS NAMES zstd.h)
        if(ZSTD_LIBRARIES AND ZSTD_INCLUDE_DIRS)
            set(ZSTD_FOUND TRUE)
        endif()
    endif()
    if(ZSTD_FOUND)
        # pkg-config returns a bare name ("zstd") plus a separate library dir. Resolve a
        # full path so the correct library links from non-default prefixes (e.g.
        # /opt/homebrew, which is not on the default link path) and so cross-built or
        # universal release libraries are picked instead of a host-arch homebrew lib.
        set(ZSTD_LINK ${ZSTD_LIBRARIES})
        if(ZSTD_LIBRARY_DIRS)
            find_library(ZSTD_LIB_FULL NAMES libzstd.a zstd_static libzstd_static zstd libzstd PATHS ${ZSTD_LIBRARY_DIRS} NO_DEFAULT_PATH)
            if(ZSTD_LIB_FULL)
                set(ZSTD_LINK ${ZSTD_LIB_FULL})
            endif()
        endif()
        add_definitions(-DHAVE_ZSTD)
        target_include_directories(niimath PRIVATE ${ZSTD_INCLUDE_DIRS})
        target_link_libraries(niimath ${ZSTD_LINK})
        message(STATUS "Zstd support: ON (${ZSTD_LINK})")
    else()
        message(STATUS "Zstd support: OFF (libzstd not found, install with: brew install zstd)")
    endif()
endif()

# For Python package, we need to install to the package directory
if(SKBUILD)
    # scikit-build sets SKBUILD environment variable
    # Install directly in the niimath package directory
    install(TARGETS ${PROGRAMS} DESTINATION niimath)
else()
    install(TARGETS ${PROGRAMS} DESTINATION bin)
endif()

# Numerical self-tests, so the CMake/MSVC/wheel toolchains are not the only paths that ship
# compiler-sensitive kernels without ever running a kernel check (release_smoke.py covers
# dispatch and rejection, not arithmetic). These are registered ONLY when their feature is on,
# so they cannot drift out of sync with the build inventory the way a separate list would.
# Nothing in CI invokes ctest yet -- run it by hand with `ctest --output-on-failure`.
if(ENABLE_SKULLSTRIP OR (NIIMATH_HAVE_CALC AND NOT EMSCRIPTEN AND NOT CMAKE_SYSTEM_NAME STREQUAL "Emscripten" AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../test/calc_selftest.c"))
    enable_testing()
    # MSVC has no separate libm; everywhere else the self-tests need it just as niimath does.
    if(MSVC)
        set(SELFTEST_MATH_LIB "")
    else()
        set(SELFTEST_MATH_LIB m)
    endif()
endif()
if(NIIMATH_HAVE_CALC AND NOT EMSCRIPTEN AND NOT CMAKE_SYSTEM_NAME STREQUAL "Emscripten" AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../test/calc_selftest.c")
    add_executable(calc_selftest
        ${CMAKE_CURRENT_SOURCE_DIR}/../test/calc_selftest.c
        ${CMAKE_CURRENT_SOURCE_DIR}/calc_expr.c)
    target_include_directories(calc_selftest PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
    target_compile_definitions(calc_selftest PRIVATE HAVE_CALC)
    if(MSVC)
        target_compile_options(calc_selftest PRIVATE /fp:precise)
    else()
        target_compile_options(calc_selftest PRIVATE -fno-fast-math -ffp-contract=off)
    endif()
    target_link_libraries(calc_selftest PRIVATE ${SELFTEST_MATH_LIB})
    add_test(NAME calc_selftest COMMAND calc_selftest)
endif()
if(ENABLE_SKULLSTRIP)
    add_executable(skullstrip_selftest
        ${CMAKE_CURRENT_SOURCE_DIR}/test_skullstrip_mesh.c
        ${CMAKE_CURRENT_SOURCE_DIR}/skullstrip.c
        ${CMAKE_CURRENT_SOURCE_DIR}/nifti_io.c)
    # nifti_io.c picks up the directory-wide -DHAVE_ZLIB/-DHAVE_ZSTD, so the test needs the same
    # include paths and libraries niimath got; inherit them rather than restating them here,
    # which would be one more list to keep in sync.
    target_include_directories(skullstrip_selftest PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR} $<TARGET_PROPERTY:niimath,INCLUDE_DIRECTORIES>)
    target_link_libraries(skullstrip_selftest PRIVATE
        $<TARGET_PROPERTY:niimath,LINK_LIBRARIES> ${SELFTEST_MATH_LIB})
    add_test(NAME skullstrip_selftest COMMAND skullstrip_selftest)
endif()
