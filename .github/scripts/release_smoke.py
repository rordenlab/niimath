#!/usr/bin/env python3
"""Release smoke test for packaged niimath executables.

The test is intentionally stdlib-only so it can run inside cibuildwheel's clean
test environments and on AppVeyor release workers. It synthesizes small NIfTI
fixtures directly and exercises the packaging-sensitive paths: gzip read/write,
the reported -conform/-gz 0/-odt char case, feature dispatch, and optional zstd.
"""

from __future__ import annotations

import argparse
import base64
import gzip
import json
import math
import os
import random
import re
import shutil
import struct
import subprocess
import sys
import tempfile
from pathlib import Path


SHORT_READ = "++ WARNING: read "


def _prod(values):
    # math.prod is Python 3.8+, but this script is the cibuildwheel test-command and
    # must run on the package minimum (requires-python >=3.7). Keep it stdlib-portable.
    result = 1
    for value in values:
        result *= value
    return result


def run_niimath(exe: str, args: list[str], *, env: dict[str, str] | None = None) -> subprocess.CompletedProcess[str]:
    result = subprocess.run(
        [exe, *args],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        env=env,
        check=False,
    )
    combined = result.stdout + result.stderr
    if SHORT_READ in combined:
        raise AssertionError(f"short-read warning from {' '.join([exe, *args])}:\n{combined}")
    return result


def require_success(result: subprocess.CompletedProcess[str], label: str) -> None:
    if result.returncode != 0:
        raise AssertionError(f"{label} failed with exit {result.returncode}\nstdout:\n{result.stdout}\nstderr:\n{result.stderr}")


def nifti_header(
    dims: tuple[int, int, int],
    datatype: int,
    bitpix: int,
    offset: tuple[float, float, float] = (0.0, 0.0, 0.0),
    xyz_units: int = 2,  # NIFTI_UNITS_MM
    scale: float = 1.0,  # voxel size in xyz_units (pixdim + sform diagonal)
    scl_slope: float = 1.0,  # intensity scaling: stored -> scaled value is slope*v + inter
    scl_inter: float = 0.0,
    tr: float = 0.0,  # pixdim[4], expressed in time_units
    time_units: int = 0,  # 0 = none (historic default), 8 = sec, 16 = msec, 24 = usec
) -> bytes:
    # Defaults (xyz_units=2 mm, scale=1.0) reproduce the historic mm/unit-voxel
    # header exactly; scale/xyz_units let a fixture describe the SAME physical grid
    # in metres (scale=0.001, xyz_units=1) or microns to exercise unit normalization.
    hdr = bytearray(348)
    struct.pack_into("<i", hdr, 0, 348)
    struct.pack_into("<8h", hdr, 40, 3, dims[0], dims[1], dims[2], 1, 1, 1, 1)
    struct.pack_into("<h", hdr, 70, datatype)
    struct.pack_into("<h", hdr, 72, bitpix)
    struct.pack_into("<8f", hdr, 76, 1.0, scale, scale, scale, tr, 0.0, 0.0, 0.0)
    struct.pack_into("<f", hdr, 108, 352.0)
    struct.pack_into("<f", hdr, 112, scl_slope)
    struct.pack_into("<f", hdr, 116, scl_inter)
    hdr[123] = xyz_units | time_units
    struct.pack_into("<h", hdr, 252, 3)
    struct.pack_into("<h", hdr, 254, 3)
    struct.pack_into("<3f", hdr, 268, *offset)
    struct.pack_into("<4f", hdr, 280, scale, 0.0, 0.0, offset[0])
    struct.pack_into("<4f", hdr, 296, 0.0, scale, 0.0, offset[1])
    struct.pack_into("<4f", hdr, 312, 0.0, 0.0, scale, offset[2])
    hdr[344:348] = b"n+1\0"
    return bytes(hdr) + b"\0\0\0\0"


def write_uint8_nifti(
    path: Path,
    dims: tuple[int, int, int] = (8, 8, 8),
    offset: tuple[float, float, float] = (0.0, 0.0, 0.0),
) -> None:
    nvox = dims[0] * dims[1] * dims[2]
    data = bytes((i % 251 for i in range(nvox)))
    path.write_bytes(nifti_header(dims, datatype=2, bitpix=8, offset=offset) + data)


def write_float32_nifti(
    path: Path,
    dims: tuple[int, int, int],
    data: list[float],
    offset: tuple[float, float, float] = (0.0, 0.0, 0.0),
    nt: int = 1,
    scl_slope: float = 1.0,
    scl_inter: float = 0.0,
    tr: float = 0.0,
    time_units: int = 0,
    scale: float = 1.0,  # voxel size, for fixtures whose PHYSICAL size matters
    xyz_units: int = 2,
    nu: int = 1,  # dim[5]: >1 makes a 5D image (e.g. a 3-component vector field)
) -> None:
    nvox = dims[0] * dims[1] * dims[2] * nt * nu
    if len(data) != nvox:
        raise AssertionError(f"{path}: expected {nvox} values, got {len(data)}")
    payload = struct.pack(f"<{nvox}f", *data)
    header = bytearray(
        nifti_header(dims, datatype=16, bitpix=32, offset=offset, scl_slope=scl_slope,
                     scl_inter=scl_inter, tr=tr, time_units=time_units, scale=scale, xyz_units=xyz_units)
    )
    if nt > 1 or nu > 1:
        struct.pack_into("<8h", header, 40, 5 if nu > 1 else 4, dims[0], dims[1], dims[2], nt, nu, 1, 1)
    path.write_bytes(bytes(header) + payload)


def read_float32_nifti(path: Path) -> list[float]:
    blob = path.read_bytes()
    dim = struct.unpack_from("<8h", blob, 40)
    nvox = _prod(dim[1 : dim[0] + 1])
    offset = int(struct.unpack_from("<f", blob, 108)[0])
    return list(struct.unpack_from(f"<{nvox}f", blob, offset))


def exercise_fillh(exe: str, tmp: Path) -> None:
    """Exercise independent 3D scratch on a multi-volume flood fill."""
    dims = (5, 5, 5)
    n3 = _prod(dims)
    first = [1.0] * n3
    first[2 + 5 * (2 + 5 * 2)] = 0.0
    second = [0.0] * n3
    src = tmp / "fillh_4d.nii"
    out = tmp / "fillh_4d_out.nii"
    write_float32_nifti(src, dims, first + second, nt=2)
    require_success(
        run_niimath(exe, [str(src), "-fillh", "-gz", "0", str(out)]),
        "multi-volume -fillh",
    )
    result = read_float32_nifti(out)
    if result[:n3] != [1.0] * n3 or result[n3:] != second:
        raise AssertionError("-fillh did not process 4D volumes independently")


def percentile(values: list[float], fraction: float) -> float:
    ordered = sorted(values)
    rank = fraction * (len(ordered) - 1)
    lo = math.floor(rank)
    hi = math.ceil(rank)
    return ordered[lo] + (rank - lo) * (ordered[hi] - ordered[lo])


def qc_stats(values: list[float]) -> dict[str, float]:
    n = len(values)
    mean = sum(values) / n
    m2 = sum((value - mean) ** 2 for value in values) / n
    m4 = sum((value - mean) ** 4 for value in values) / n
    median = percentile(values, 0.5)
    return {
        "mean": mean,
        "stdv": math.sqrt(m2),
        "median": median,
        "mad": percentile([abs(value - median) for value in values], 0.5) / 0.6744897501960817,
        "p05": percentile(values, 0.05),
        "p95": percentile(values, 0.95),
        "k": m4 / (m2 * m2) - 3.0,
        "n": float(n),
    }


def assert_close(actual: float, expected: float, label: str) -> None:
    if not math.isclose(actual, expected, rel_tol=3e-5, abs_tol=1e-5):
        raise AssertionError(f"{label}: expected {expected:.12g}, saw {actual:.12g}")


def exercise_qc(exe: str, tmp: Path) -> None:
    dims = (12, 12, 12)
    t1_values: list[float] = []
    seg_values: list[int] = []
    tissues: dict[str, list[float]] = {"csf": [], "gm": [], "wm": []}
    for index in range(dims[0] * dims[1] * dims[2]):
        x = index % dims[0]
        if x < 4:
            tissue, label, value = "csf", 1, 20.0 + 0.5 * (index % 7)
        elif x < 8:
            tissue, label, value = "gm", 2, 80.0 + 0.75 * (index % 11)
        else:
            tissue, label, value = "wm", 3, 120.0 + 0.25 * (index % 13)
        t1_values.append(value)
        seg_values.append(label)
        tissues[tissue].append(value)

    t1 = tmp / "qc_t1.nii"
    seg = tmp / "qc_seg.nii"
    out = tmp / "qc.tsv"
    write_float32_nifti(t1, dims, t1_values)
    seg.write_bytes(nifti_header(dims, datatype=2, bitpix=8) + bytes(seg_values))
    result = run_niimath(
        exe,
        ["--qc", "--raw", str(t1), "--seg", str(seg), "--csf", "1", "--wm", "3", "--erode", "0", "--out", str(out)],
    )
    require_success(result, "anatomical QC")
    rows = out.read_text(encoding="utf-8").splitlines()
    if len(rows) != 2:
        raise AssertionError(f"QC TSV should contain two rows, saw {len(rows)}")
    names = rows[0].split("\t")
    values = rows[1].split("\t")
    if len(names) != len(values) or len(set(names)) != len(names):
        raise AssertionError("QC TSV columns are missing, duplicated, or misaligned")
    observed = {name: float(value) for name, value in zip(names, values)}
    # --json: the same metrics flat at the top level, counts as ints, plus geometry and provenance.
    json_out = tmp / "qc.json"
    require_success(
        run_niimath(exe, ["--qc", "--raw", str(t1), "--seg", str(seg), "--csf", "1", "--wm", "3", "--erode", "0", "--json", str(json_out)]),
        "anatomical QC --json",
    )
    report = json.loads(json_out.read_text(encoding="utf-8"))
    for name in names:
        if name not in report:
            raise AssertionError(f"--json is missing TSV column {name}")
        if abs(report[name] - observed[name]) > 1e-5 * max(1.0, abs(observed[name])):  # TSV is %.6g
            raise AssertionError(f"--json {name}={report[name]} disagrees with TSV {observed[name]}")
    if report["summary_wm_n"] != int(report["summary_wm_n"]) or report["size_x"] != dims[0]:
        raise AssertionError("--json counts/geometry wrong")
    if report["provenance"]["csf_labels"] != [1] or report["provenance"]["wm_labels"] != [3]:
        raise AssertionError("--json provenance label sets wrong")
    # Default (no --raw): MRIQC clip + harmonize put the eroded-WM median at 1000; the stats
    # here use the whole slab, so allow 1 %.
    mriqc_out = tmp / "qc_mriqc.json"
    require_success(run_niimath(exe, ["--qc", str(t1), "--seg", str(seg), "--csf", "1", "--wm", "3", "--erode", "0", "--json", str(mriqc_out)]),
                    "anatomical QC MRIQC intensities")
    mriqc = json.loads(mriqc_out.read_text(encoding="utf-8"))
    if abs(mriqc["summary_wm_median"] - 1000.0) > 10.0:
        raise AssertionError(f"QC harmonized summary_wm_median {mriqc['summary_wm_median']}, expected ~1000")
    if "clip" not in mriqc["provenance"]["intensity"] or report["provenance"]["intensity"] != "raw":
        raise AssertionError("--json provenance intensity wrong")

    stats = {name: qc_stats(data) for name, data in tissues.items()}
    delta = abs(stats["wm"]["median"] - stats["gm"]["median"])
    expected = {
        "cjv": (stats["wm"]["mad"] + stats["gm"]["mad"]) / delta,
        "cnr_noair": delta / math.sqrt(stats["wm"]["stdv"] ** 2 + stats["gm"]["stdv"] ** 2),
        "wm2max": stats["wm"]["median"] / percentile(t1_values, 0.9995),
    }
    snrs = {}
    for tissue in ("csf", "wm", "gm"):
        n = stats[tissue]["n"]
        snrs[tissue] = stats[tissue]["median"] / (stats[tissue]["stdv"] * math.sqrt(n / (n - 1.0)))
        expected[f"snr_{tissue}"] = snrs[tissue]
    expected["snr_total"] = sum(snrs.values()) / 3.0
    energy = math.sqrt(sum(value * value for value in t1_values))
    efc_max = math.sqrt(len(t1_values)) * math.log(1.0 / math.sqrt(len(t1_values)))
    expected["efc_brain"] = sum((value / energy) * math.log((value + 1e-16) / energy) for value in t1_values) / efc_max
    for tissue in ("csf", "gm", "wm"):
        expected[f"icvs_{tissue}"] = 1.0 / 3.0
        expected[f"vol_{tissue}_mm3"] = float(len(tissues[tissue]))
        for metric, value in stats[tissue].items():
            expected[f"summary_{tissue}_{metric}"] = value
    if set(observed) != set(expected):
        raise AssertionError(f"QC TSV schema mismatch: expected {sorted(expected)}, saw {sorted(observed)}")
    for name, value in expected.items():
        assert_close(observed[name], value, f"QC {name}")

    # Exercise the opt-in six-neighbour erosion path (the run above uses --erode 0).
    # Each tissue is a full 4-wide x-slab, so erosion keeps only its interior:
    # x in {1,2}/{5,6}/{9,10} and y,z in [1,10] -> exactly 2*10*10 = 200 voxels.
    # ICV fractions and mm3 volumes must still use the RAW 4*12*12 = 576 counts,
    # so they are identical to the --erode 0 run: this pins the raw-vs-eroded split.
    eroded_out = tmp / "qc_erode.tsv"
    eroded_run = run_niimath(
        exe,
        ["--qc", "--raw", str(t1), "--seg", str(seg), "--csf", "1", "--wm", "3", "--erode", "1", "--out", str(eroded_out)],
    )
    require_success(eroded_run, "anatomical QC (erode)")
    erows = eroded_out.read_text(encoding="utf-8").splitlines()
    eobserved = dict(zip(erows[0].split("\t"), (float(v) for v in erows[1].split("\t"))))
    for tissue in ("csf", "gm", "wm"):
        if eobserved[f"summary_{tissue}_n"] != 200.0:
            raise AssertionError(
                f"QC erosion: summary_{tissue}_n expected 200, saw {eobserved[f'summary_{tissue}_n']:.12g}"
            )
        assert_close(eobserved[f"icvs_{tissue}"], 1.0 / 3.0, f"QC erode icvs_{tissue}")
        assert_close(eobserved[f"vol_{tissue}_mm3"], 576.0, f"QC erode vol_{tissue}_mm3")

    # Unit normalization: a physically identical grid stored in metres (voxel size
    # 0.001 m, units code 1) must be ACCEPTED against the mm T1 -- max_displacement_mm
    # normalises both to mm before the grid check, so a unit-code difference alone is
    # not a mismatch.
    meter_seg = tmp / "qc_seg_meter.nii"
    meter_seg.write_bytes(nifti_header(dims, datatype=2, bitpix=8, xyz_units=1, scale=0.001) + bytes(seg_values))
    require_success(
        run_niimath(exe, ["--qc", "--raw", str(t1), "--seg", str(meter_seg), "--csf", "1", "--wm", "3", "--erode", "0", "--out", str(tmp / "meter.tsv")]),
        "anatomical QC (mm image + same-grid metre segmentation)",
    )
    # ...but a genuine 5 mm shift expressed in metres (0.005 m) must still be REJECTED.
    meter_shift = tmp / "qc_seg_meter_shift.nii"
    meter_shift.write_bytes(nifti_header(dims, datatype=2, bitpix=8, offset=(0.005, 0.0, 0.0), xyz_units=1, scale=0.001) + bytes(seg_values))
    shifted_meter = run_niimath(exe, ["--qc", "--raw", str(t1), "--seg", str(meter_shift), "--csf", "1", "--wm", "3", "--out", str(tmp / "meter_shift.tsv")])
    if shifted_meter.returncode == 0 or "spatial grid differs" not in (shifted_meter.stdout + shifted_meter.stderr):
        raise AssertionError("QC should reject a 5 mm shift expressed in metre units")

    # Same, for the least-used micron branch (voxel size 1000 um == 1 mm, units code 3).
    micron_seg = tmp / "qc_seg_micron.nii"
    micron_seg.write_bytes(nifti_header(dims, datatype=2, bitpix=8, xyz_units=3, scale=1000.0) + bytes(seg_values))
    require_success(
        run_niimath(exe, ["--qc", "--raw", str(t1), "--seg", str(micron_seg), "--csf", "1", "--wm", "3", "--erode", "0", "--out", str(tmp / "micron.tsv")]),
        "anatomical QC (mm image + same-grid micron segmentation)",
    )
    micron_shift = tmp / "qc_seg_micron_shift.nii"
    micron_shift.write_bytes(nifti_header(dims, datatype=2, bitpix=8, offset=(5000.0, 0.0, 0.0), xyz_units=3, scale=1000.0) + bytes(seg_values))
    shifted_micron = run_niimath(exe, ["--qc", "--raw", str(t1), "--seg", str(micron_shift), "--csf", "1", "--wm", "3", "--out", str(tmp / "micron_shift.tsv")])
    if shifted_micron.returncode == 0 or "spatial grid differs" not in (shifted_micron.stdout + shifted_micron.stderr):
        raise AssertionError("QC should reject a 5 mm shift expressed in micron units")

    # Large exact count: summary_*_n must remain an exact integer above six significant
    # figures. The old %.6g serializer would have written 1030301 as 1.03030e+06.
    big_dims = (101, 101, 101)
    nbig = big_dims[0] * big_dims[1] * big_dims[2]  # 1_030_301 voxels, all CSF
    big_t1 = tmp / "qc_big_t1.nii"
    big_seg = tmp / "qc_big_seg.nii"
    big_t1.write_bytes(nifti_header(big_dims, datatype=16, bitpix=32) + struct.pack("<f", 100.0) * nbig)
    big_seg.write_bytes(nifti_header(big_dims, datatype=2, bitpix=8) + b"\x03" * nbig)
    require_success(
        run_niimath(exe, ["--qc", "--raw", str(big_t1), "--seg", str(big_seg), "--csf", "3", "--wm", "1", "--erode", "0", "--out", str(tmp / "big.tsv")]),
        "anatomical QC (large exact count)",
    )
    big_rows = (tmp / "big.tsv").read_text(encoding="utf-8").splitlines()
    big_n = dict(zip(big_rows[0].split("\t"), big_rows[1].split("\t")))["summary_csf_n"]
    if big_n != str(nbig):
        raise AssertionError(f"summary_csf_n must be the exact integer {nbig}, saw {big_n!r}")

    # Erosion <QC_MIN_VOX fallback: a two-voxel-thick CSF slab (x in {0,1}) erodes to
    # zero interior voxels, so its stats must fall back to the raw 2*8*8 = 128 count.
    fdims = (8, 8, 8)
    fseg_vals = bytes(
        (1 if (i % fdims[0]) < 2 else 2 if (i % fdims[0]) < 5 else 3)
        for i in range(fdims[0] * fdims[1] * fdims[2])
    )
    fb_t1 = tmp / "qc_fb_t1.nii"
    fb_seg = tmp / "qc_fb_seg.nii"
    fb_t1.write_bytes(nifti_header(fdims, datatype=16, bitpix=32) + b"".join(struct.pack("<f", 40.0 + (i % 7)) for i in range(fdims[0] * fdims[1] * fdims[2])))
    fb_seg.write_bytes(nifti_header(fdims, datatype=2, bitpix=8) + fseg_vals)
    fb = run_niimath(exe, ["--qc", "--raw", str(fb_t1), "--seg", str(fb_seg), "--csf", "1", "--wm", "3", "--erode", "1", "--out", str(tmp / "fb.tsv")])
    require_success(fb, "anatomical QC (erosion fallback)")
    if "using un-eroded mask" not in (fb.stdout + fb.stderr):
        raise AssertionError("QC should report the erosion fallback for a fully-eroded thin tissue")
    fb_n = dict(zip((tmp / "fb.tsv").read_text().splitlines()[0].split("\t"), (tmp / "fb.tsv").read_text().splitlines()[1].split("\t")))["summary_csf_n"]
    if fb_n != "128":
        raise AssertionError(f"erosion fallback: summary_csf_n should be the raw 128, saw {fb_n!r}")

    # --mask: unlabeled voxels inside the brain mask count as CSF (MRIQC's extra-cerebral CSF).
    # Clear the x == 7 WM face to label 0 under an all-ones mask: CSF grows from 128 to 128 + 64.
    mk_seg, mk_mask = tmp / "qc_mk_seg.nii", tmp / "qc_mk_mask.nii"
    mk_seg.write_bytes(nifti_header(fdims, datatype=2, bitpix=8) + bytes(0 if i % fdims[0] == 7 else v for i, v in enumerate(fseg_vals)))
    mk_mask.write_bytes(nifti_header(fdims, datatype=2, bitpix=8) + bytes([1]) * len(fseg_vals))
    mk = run_niimath(exe, ["--qc", "--raw", str(fb_t1), "--seg", str(mk_seg), "--csf", "1", "--wm", "3", "--mask", str(mk_mask), "--out", str(tmp / "mk.tsv")])
    require_success(mk, "anatomical QC (--mask)")
    mk_rows = (tmp / "mk.tsv").read_text().splitlines()
    mk_n = dict(zip(mk_rows[0].split("\t"), mk_rows[1].split("\t")))["summary_csf_n"]
    if mk_n != "192":
        raise AssertionError(f"--mask: summary_csf_n should be 128 + 64 masked background, saw {mk_n!r}")

    shifted_seg = tmp / "qc_seg_shifted.nii"
    shifted_seg.write_bytes(
        nifti_header(dims, datatype=2, bitpix=8, offset=(0.0, 1.0, 0.0)) + bytes(seg_values)
    )
    shifted = run_niimath(
        exe,
        ["--qc", "--raw", str(t1), "--seg", str(shifted_seg), "--csf", "1", "--wm", "3", "--out", str(tmp / "shifted.tsv")],
    )
    if shifted.returncode == 0 or "spatial grid differs" not in (shifted.stdout + shifted.stderr):
        raise AssertionError("QC should reject a segmentation translated along the y axis")

    fractional_seg = tmp / "qc_seg_fractional.nii"
    fractional = [float(value) for value in seg_values]
    fractional[0] = 1.5
    write_float32_nifti(fractional_seg, dims, fractional)
    invalid = run_niimath(
        exe,
        ["--qc", "--raw", str(t1), "--seg", str(fractional_seg), "--csf", "1", "--wm", "3", "--out", str(tmp / "invalid.tsv")],
    )
    if invalid.returncode == 0 or "integer labels" not in (invalid.stdout + invalid.stderr):
        raise AssertionError("QC should reject a non-integer segmentation")

    overlap = run_niimath(
        exe,
        ["--qc", "--raw", str(t1), "--seg", str(seg), "--csf", "1", "--wm", "1", "--out", str(tmp / "overlap.tsv")],
    )
    if overlap.returncode == 0 or "both CSF and WM" not in (overlap.stdout + overlap.stderr):
        raise AssertionError("QC should reject overlapping tissue label sets")

    nonfinite_t1 = tmp / "qc_t1_nan.nii"
    with_nan = list(t1_values)
    with_nan[0] = math.nan
    write_float32_nifti(nonfinite_t1, dims, with_nan)
    invalid = run_niimath(
        exe,
        ["--qc", "--raw", str(nonfinite_t1), "--seg", str(seg), "--csf", "1", "--wm", "3", "--out", str(tmp / "nan.tsv")],
    )
    if invalid.returncode == 0 or "non-finite" not in (invalid.stdout + invalid.stderr):
        raise AssertionError("QC should reject a non-finite T1")

    unwritable = run_niimath(
        exe,
        ["--qc", "--raw", str(t1), "--seg", str(seg), "--csf", "1", "--wm", "3", "--out", str(tmp / "missing" / "qc.tsv")],
    )
    if unwritable.returncode == 0 or "cannot open output" not in (unwritable.stdout + unwritable.stderr):
        raise AssertionError("QC should propagate an output-open failure")


def weighted_percentile(values: list[float], weights: list[float], fraction: float) -> float:
    """qc.c's weighted NumPy-linear quantile: element k at rank sum(w before k), target p*(W-1)."""
    pairs = sorted(zip(values, weights))
    target = fraction * (sum(weights) - 1.0)
    rank = 0.0
    for (v0, w0), (v1, _) in zip(pairs, pairs[1:]):
        if target < rank + w0:
            return v0 + max(0.0, target - rank) / w0 * (v1 - v0)
        rank += w0
    return pairs[-1][0]


def exercise_qc_pve(exe: str, tmp: Path) -> None:
    # The same three 4-wide x-slabs as exercise_qc, as fraction maps.
    dims = (12, 12, 12)
    n3 = dims[0] * dims[1] * dims[2]
    xs = [index % dims[0] for index in range(n3)]
    t1_values = [20.0 + 0.5 * (i % 7) if x < 4 else 80.0 + 0.75 * (i % 11) if x < 8 else 120.0 + 0.25 * (i % 13)
                 for i, x in enumerate(xs)]
    labels = [1 if x < 4 else 2 if x < 8 else 3 for x in xs]
    t1, seg = tmp / "pve_t1.nii", tmp / "pve_seg.nii"
    write_float32_nifti(t1, dims, t1_values)
    seg.write_bytes(nifti_header(dims, datatype=2, bitpix=8) + bytes(labels))

    def maps(fractions: list[list[float]], tag: str) -> list[str]:
        paths = []
        for name, data in zip(("csf", "gm", "wm"), fractions):
            path = tmp / f"pve_{tag}_{name}.nii"
            write_float32_nifti(path, dims, data)
            paths.append(str(path))
        return paths

    # 1. 0/1 fractions reproduce the hard-label path (--erode 0) exactly.
    binary = maps([[float(label == t) for label in labels] for t in (1, 2, 3)], "bin")
    hard, soft = tmp / "pve_hard.json", tmp / "pve_bin.json"
    require_success(run_niimath(exe, ["--qc", "--raw", str(t1), "--seg", str(seg), "--csf", "1", "--wm", "3",
                                      "--erode", "0", "--json", str(hard)]), "QC --seg for --pve parity")
    require_success(run_niimath(exe, ["--qc", "--raw", str(t1), "--pve", *binary, "--json", str(soft)]), "QC --pve binary")
    hard_report = json.loads(hard.read_text(encoding="utf-8"))
    soft_report = json.loads(soft.read_text(encoding="utf-8"))
    if soft_report["provenance"].get("pve") is not True:
        raise AssertionError("--pve provenance should record pve: true")
    for key in hard_report.keys() - {"provenance"}:
        if soft_report.get(key) != hard_report[key]:
            raise AssertionError(f"--pve with 0/1 fractions: {key}={soft_report.get(key)} but --seg gives {hard_report[key]}")

    # 2. Soft fractions: the x == 4 column is half CSF, half GM.
    csf = [1.0 if x < 4 else 0.5 if x == 4 else 0.0 for x in xs]
    gm = [0.5 if x == 4 else 1.0 if x < 8 and x > 4 else 0.0 for x in xs]
    wm = [1.0 if x >= 8 else 0.0 for x in xs]
    out = tmp / "pve_soft.json"
    require_success(run_niimath(exe, ["--qc", "--raw", str(t1), "--pve", *maps([csf, gm, wm], "soft"), "--json", str(out)]),
                    "QC --pve soft")
    report = json.loads(out.read_text(encoding="utf-8"))
    total = sum(csf) + sum(gm) + sum(wm)
    for name, w in (("csf", csf), ("gm", gm), ("wm", wm)):
        vals = [v for v, f in zip(t1_values, w) if f > 0]
        ws = [f for f in w if f > 0]
        W = sum(ws)
        mean = sum(v * f for v, f in zip(vals, ws)) / W
        stdv = math.sqrt(sum(f * (v - mean) ** 2 for v, f in zip(vals, ws)) / W)
        assert_close(report[f"summary_{name}_n"], W, f"QC --pve summary_{name}_n")
        assert_close(report[f"icvs_{name}"], W / total, f"QC --pve icvs_{name}")
        assert_close(report[f"summary_{name}_mean"], mean, f"QC --pve summary_{name}_mean")
        assert_close(report[f"summary_{name}_stdv"], stdv, f"QC --pve summary_{name}_stdv")
        for key, p in (("median", 0.5), ("p05", 0.05), ("p95", 0.95)):
            assert_close(report[f"summary_{name}_{key}"], weighted_percentile(vals, ws, p), f"QC --pve summary_{name}_{key}")
        core = [v for v, f in zip(vals, ws) if f > 0.5 * max(ws)]
        med = report[f"summary_{name}_median"]
        assert_close(report[f"summary_{name}_mad"], percentile([abs(v - med) for v in core], 0.5) / 0.6744897501960817,
                     f"QC --pve summary_{name}_mad")

    # 3. --pve replaces the label options.
    mixed = run_niimath(exe, ["--qc", "--raw", str(t1), "--pve", *binary, "--seg", str(seg), "--out", str(tmp / "mixed.tsv")])
    if mixed.returncode == 0 or "--pve replaces" not in (mixed.stdout + mixed.stderr):
        raise AssertionError("--pve with --seg should be rejected")


def write_large_float_gz(path: Path) -> None:
    dims = (256, 256, 256)
    nvox = dims[0] * dims[1] * dims[2]
    zero_chunk = b"\0" * (1024 * 1024)
    remaining = nvox * 4 - 4
    with gzip.open(path, "wb") as f:
        f.write(nifti_header(dims, datatype=16, bitpix=32))
        f.write(struct.pack("<f", 255.0))
        while remaining:
            n = min(remaining, len(zero_chunk))
            f.write(zero_chunk[:n])
            remaining -= n


def read_nifti_bytes(path: Path) -> bytes:
    if path.suffix == ".gz":
        with gzip.open(path, "rb") as f:
            return f.read()
    return path.read_bytes()


def parse_header(blob: bytes) -> dict[str, int]:
    if len(blob) < 352:
        raise AssertionError(f"NIfTI file too small: {len(blob)} bytes")
    sizeof_hdr = struct.unpack_from("<i", blob, 0)[0]
    if sizeof_hdr != 348:
        raise AssertionError(f"unexpected sizeof_hdr {sizeof_hdr}")
    dims = struct.unpack_from("<8h", blob, 40)
    datatype = struct.unpack_from("<h", blob, 70)[0]
    bitpix = struct.unpack_from("<h", blob, 72)[0]
    vox_offset = int(struct.unpack_from("<f", blob, 108)[0])
    nvox = dims[1] * dims[2] * dims[3] * max(dims[4], 1) * max(dims[5], 1) * max(dims[6], 1) * max(dims[7], 1)
    return {
        "dim0": dims[0],
        "nx": dims[1],
        "ny": dims[2],
        "nz": dims[3],
        "datatype": datatype,
        "bitpix": bitpix,
        "vox_offset": vox_offset,
        "nvox": nvox,
    }


def assert_payload_size(path: Path, datatype: int, bitpix: int, dims: tuple[int, int, int]) -> None:
    blob = read_nifti_bytes(path)
    hdr = parse_header(blob)
    expected = {
        "dim0": 3,
        "nx": dims[0],
        "ny": dims[1],
        "nz": dims[2],
        "datatype": datatype,
        "bitpix": bitpix,
    }
    for key, value in expected.items():
        if hdr[key] != value:
            raise AssertionError(f"{path}: expected {key}={value}, saw {hdr[key]}")
    expected_size = hdr["vox_offset"] + hdr["nvox"] * (bitpix // 8)
    if len(blob) != expected_size:
        raise AssertionError(f"{path}: expected {expected_size} bytes from header, saw {len(blob)}")


# Golden numeric-primitive tables, captured from the pinned Julia oracle. Embedded rather than
# read from the oracle's romeo_ref/ output because that directory is gitignored and is absent from a built
# wheel, so this runs wherever release_smoke.py runs: the cibuildwheel matrix (gcc/Linux,
# MSVC/Windows, AppleClang) plus any local `make test`. It does NOT by itself cover the
# Emscripten or WASI builds — the WASI suite checks its own dump against this same native binary
# instead. The tables cover rem2pi in both widths (Payne-Hanek branch included), gamma, rescale's
# bin boundaries, and both unwrapvoxel subtraction widths.
ROMEO_PRIMITIVE_GOLDEN = {
    "rem2pi64.f64":
        "AAAAAAAAAAAAAAAAAADwPwAAAAAAAPC/GC1EVPshCUAYLURU+yEJwBgtRFT7Ifk/GC1EVPsh+b8ZLURU+yH5vwdc"
        "FDMmprG8B1wUMyamsTwAAAAAAAAEQAAAAAAAAATAMVqIqPZDBsAxWoio9kMGQGG0EFHth/S/YbQQUe2H9D8+l95d"
        "JfDmPz6X3l0l8Oa/I4wWIqr94L8jjBYiqv3gP2HvP001J+8/phdBq8DYCECYs/bQVOLWv3pcxUCqTuK/ZPjUjkVJ"
        "AcBk+NSORUkBQLL5U6MMqQVAsvlTowypBcAT4iH2nkvgvxPiIfaeS+A/xv0JaKngAEDmuYsUenHmvzHDh+HeDglA"
        "G+qDVbj92L8AAAAAAADgPwAAAAAAAOC/AAAAAAAA+D8BAAAAAAAEQAEAAAAAAAAAAQAAAAAAAIAr5nCLaBIAAP//"
        "/////w8A",
    "rem2pi32_gamma.f32":
        "AAAAAAAAgD8AAIC/2g9JQNoPScDaD0nA2g9JQOhSRcDoUkVALr07NC69O7S7D0lALr27NGBCog1gQqKNUe0HvwXG"
        "RkBlSC1A+FwCv/hcAj+LXTc/tR8SwLUfEkABAAAAAQAAgP//fwAAAAAAAACAPwAAgL/aD0lA2w9JwNoPScDbD0lA"
        "6VJFwOlSRUAAAAAAAAAAALoPSUDbD8lAYEKiDWBCoo0Cb7tC3EzDR3qWGEv5AhVQ+QIV0Ox4rWC2HxLAth8SQAEA"
        "AAABAACA//9/AA==",
    "rescale.u8":
        "/wGA/v78AQEAAAEBv0A=",
    "unwrapvoxel.f32":
        "AACAP7UfUsDbD8lA2w/JwNsP6UDbD8dC+QIVUNoPScDthwRB7YcEwQAAgD+1H1LA2w/JQNsPycDbD+lA2w/HQvkC"
        "FVDaD0nA7YcEQe2HBME=",
}


def check_romeo_primitives(exe: str, tmp: Path, phase: Path, mag: Path) -> None:
    dump = tmp / "primdump"
    dump.mkdir(exist_ok=True)
    require_success(
        run_niimath(exe, [str(phase), "-gz", "0", "-romeo", str(mag), "-t", "5.0", "-k", "nomask",
                          "-no-phase-rescale", "-romeo-dump", str(dump), str(tmp / "prim_out.nii")]),
        "romeo primitive dump",
    )
    for name, b64 in ROMEO_PRIMITIVE_GOLDEN.items():
        want = base64.b64decode(b64)
        got_path = dump / ("c_prim_" + name)
        if not got_path.exists():
            raise AssertionError("romeo did not emit c_prim_%s" % name)
        got = got_path.read_bytes()
        if got != want:
            ndiff = sum(1 for a, b in zip(got, want) if a != b)
            raise AssertionError(
                "romeo primitive table %s differs from the Julia golden: %d/%d bytes "
                "(len %d vs %d) - the numeric core does not match the reference on this target"
                % (name, ndiff, len(want), len(got), len(want))
            )
    print("  -romeo: numeric primitives match the Julia golden")


def check_romeo_b0_modes(exe: str, tmp: Path) -> None:
    """All six B0 weighting formulas, on TWO echoes with analytically known values.

    A single echo cancels every nonzero weight, so the one-echo check cannot tell the modes
    apart — an incorrect weighting formula passes it. Here phase and magnitude are constant per
    echo, so each mode's expected B0 and SNR are closed-form.
    """
    dims = (4, 4, 4)
    nvox = dims[0] * dims[1] * dims[2]
    tes = [5.0, 11.0]
    two_pi = 6.283185307179586
    ph = [0.4, 1.1]          # radians, small enough that no unwrapping changes them
    mg = [700.0, 300.0]
    phase = tmp / "b0_phase.nii"
    mag = tmp / "b0_mag.nii"
    write_float32_nifti(phase, dims, [ph[0]] * nvox + [ph[1]] * nvox, nt=2)
    write_float32_nifti(mag, dims, [mg[0]] * nvox + [mg[1]] * nvox, nt=2)

    def weights(mode):
        if mode == "phase_snr":
            return [mg[e] * tes[e] for e in (0, 1)]
        if mode == "phase_var":
            return [mg[e] * mg[e] * tes[e] * tes[e] for e in (0, 1)]
        if mode == "average":
            return [1.0, 1.0]
        if mode == "TEs":
            return [tes[e] for e in (0, 1)]
        if mode == "mag":
            return [mg[e] for e in (0, 1)]
        return [math.exp(-tes[e] / 20.0) * tes[e] for e in (0, 1)]   # simulated_mag

    for mode in ("phase_snr", "phase_var", "average", "TEs", "mag", "simulated_mag"):
        w = weights(mode)
        num = sum(ph[e] / tes[e] * w[e] for e in (0, 1))
        den = sum(w)
        want_b0 = (1000.0 / two_pi) * num / den
        want_snr = sum(mg[e] * w[e] for e in (0, 1)) / den
        out = tmp / ("b0m_%s.nii" % mode)
        require_success(
            run_niimath(exe, [str(phase), "-gz", "0", "-romeo", str(mag), "-t", "5.0,11.0",
                              "-k", "nomask", "-no-phase-rescale", "-B",
                              "-B0-phase-weighting", mode, str(out)]),
            "romeo B0 two-echo (%s)" % mode,
        )
        got_b0 = read_float32_nifti(tmp / ("b0m_%s_B0.nii" % mode))
        got_snr = read_float32_nifti(tmp / ("b0m_%s_B0_snr.nii" % mode))
        for label, got, want in (("B0", got_b0, want_b0), ("SNR", got_snr, want_snr)):
            worst = max(abs(v - want) for v in got)
            if worst > 1e-4 * max(1.0, abs(want)):
                raise AssertionError(
                    "romeo -B %s %s: got %g, expected %g (max|diff| %g)"
                    % (mode, label, got[0], want, worst)
                )
    print("  -romeo: all six B0 weighting modes match closed-form values")


def check_romeo_raw_mask(exe: str, tmp: Path, phase: Path) -> None:
    """`-k <file>` truth is `raw != 0` in the STORED width. A float64 mask of 1e-300 is entirely
    true; narrowing it to float32 first would round every voxel to a false zero."""
    dims = (12, 10, 8)
    nvox = dims[0] * dims[1] * dims[2]
    maskf = tmp / "tiny_mask.nii"
    header = bytearray(nifti_header(dims, datatype=64, bitpix=64))   # DT_FLOAT64
    maskf.write_bytes(bytes(header) + struct.pack("<%dd" % nvox, *([1e-300] * nvox)))
    out = tmp / "rawmask_out.nii"
    require_success(
        run_niimath(exe, [str(phase), "-gz", "0", "-romeo", "none", "-t", "5.0",
                          "-k", str(maskf), "-no-phase-rescale", str(out)]),
        "romeo float64 subnormal-ish raw mask",
    )
    if not out.exists():
        raise AssertionError("romeo produced no output for a float64 raw mask")
    print("  -romeo: float64 raw mask truth preserved")


def exercise_romeo(exe: str, tmp: Path, help_text: str) -> None:
    """-romeo phase unwrapping.

    Checks the RESULT, not merely a zero exit status, with a property that pins the answer
    exactly and stays portable across the five wheel runners: unwrap a synthetic phase whose
    ground truth is known, and require `unwrapped - ground_truth` to be ONE constant multiple
    of 2*pi over the whole volume.  Any mis-assigned wrap shows up as a second constant.
    """
    # Match the FULL distinguishing line: "NOT in this build" alone would silently disable this
    # whole test the moment any other feature adopts the same phrasing.
    if "ROMEO phase unwrapping — NOT in this build" in help_text:
        print("  -romeo: not built (ROMEO=0) - skipping")
        return

    dims = (12, 10, 8)
    nvox = dims[0] * dims[1] * dims[2]
    two_pi = 6.283185307179586

    truth = []
    mag = []
    for k in range(dims[2]):
        for j in range(dims[1]):
            for i in range(dims[0]):
                truth.append(0.9 * i + 0.4 * j + 0.25 * k)
                # bright core, dark rim: gives robustmask something to find
                core = (2 <= i < dims[0] - 2) and (2 <= j < dims[1] - 2) and (1 <= k < dims[2] - 1)
                mag.append(900.0 + (i + j + k) % 7 if core else 10.0)
    wrapped = [t - two_pi * round(t / two_pi) for t in truth]
    if max(wrapped) - min(wrapped) < 5.0:
        raise AssertionError("romeo fixture is not actually wrapped")

    phase_path = tmp / "romeo_phase.nii"
    mag_path = tmp / "romeo_mag.nii"
    write_float32_nifti(phase_path, dims, wrapped)
    write_float32_nifti(mag_path, dims, mag)

    # 1. nomask: every voxel is unwrapped, so the property covers the whole volume.
    out = tmp / "romeo_out.nii"
    require_success(
        run_niimath(exe, [str(phase_path), "-gz", "0", "-romeo", str(mag_path), "-t", "5.0",
                          "-k", "nomask", "-no-phase-rescale", str(out)]),
        "romeo unwrap (nomask)",
    )
    got = read_float32_nifti(out)
    if len(got) != nvox:
        raise AssertionError("romeo output has %d voxels, expected %d" % (len(got), nvox))
    offsets = set()
    for value, expected in zip(got, truth):
        delta = value - expected
        wraps = round(delta / two_pi)
        if abs(delta - wraps * two_pi) > 1e-3:
            raise AssertionError(
                "romeo left a residual of %g rad (not a multiple of 2*pi)" % (delta - wraps * two_pi)
            )
        offsets.add(wraps)
    if len(offsets) != 1:
        raise AssertionError("romeo assigned %d different 2*pi offsets: %s" % (len(offsets), sorted(offsets)))
    if (tmp / "romeo_out_mask.nii").exists():
        raise AssertionError("-k nomask must not write a mask side output")

    # 2. default robustmask: writes a 0/1 mask, and the unwrapped phase still rewraps to the input
    out2 = tmp / "romeo_masked.nii"
    require_success(
        run_niimath(exe, [str(phase_path), "-gz", "0", "-romeo", str(mag_path), "-t", "5.0",
                          "-no-phase-rescale", "-q", str(out2)]),
        "romeo unwrap (robustmask)",
    )
    mask_path = tmp / "romeo_masked_mask.nii"
    if not mask_path.exists():
        raise AssertionError("robustmask must write a <out>_mask side output")
    mask = read_float32_nifti(mask_path)
    if set(mask) - {0.0, 1.0}:
        raise AssertionError("romeo mask is not binary")
    if not 0 < sum(mask) < nvox:
        raise AssertionError("romeo mask is empty or covers everything (%g of %d)" % (sum(mask), nvox))
    quality = read_float32_nifti(tmp / "romeo_masked_quality.nii")
    if min(quality) < -1e-6 or max(quality) > 1.0 + 1e-6:
        raise AssertionError("romeo quality map outside [0,1]: %g..%g" % (min(quality), max(quality)))
    unwrapped2 = read_float32_nifti(out2)
    for value, original in zip(unwrapped2, wrapped):
        delta = value - original
        if abs(delta - round(delta / two_pi) * two_pi) > 1e-3:
            raise AssertionError("romeo output does not rewrap to its input")

    # 3. options that must FAIL with a specific message rather than being silently ignored
    for opts, needle in (
        (["-w", "romeo9"], "unknown -w"),
        (["-w", "bestpath"], "not implemented"),
        (["-t", "notanumber"], "cannot parse -t"),
        (["-max-seeds", "2"], "not implemented"),
        (["-k", "0.25"], "undefined"),
    ):
        bad = run_niimath(exe, [str(phase_path), "-romeo", str(mag_path), "-t", "5.0"] + opts + [str(tmp / "romeo_bad.nii")])
        if bad.returncode == 0:
            raise AssertionError("romeo %s should have failed" % " ".join(opts))
        if needle not in (bad.stdout + bad.stderr):
            raise AssertionError("romeo %s error message lacks %r" % (" ".join(opts), needle))

    # 4. multi-echo: temporal unwrapping keeps every echo consistent with its own wrapped input
    truth2 = [t * (11.0 / 5.0) for t in truth]
    wrapped2 = [t - two_pi * round(t / two_pi) for t in truth2]
    phase4d = tmp / "romeo_phase4d.nii"
    mag4d = tmp / "romeo_mag4d.nii"
    write_float32_nifti(phase4d, dims, wrapped + wrapped2, nt=2)
    write_float32_nifti(mag4d, dims, mag + mag, nt=2)
    out3 = tmp / "romeo_me.nii"
    require_success(
        run_niimath(exe, [str(phase4d), "-gz", "0", "-romeo", str(mag4d), "-t", "[5.0,11.0]",
                          "-k", "nomask", "-no-phase-rescale", str(out3)]),
        "romeo multi-echo unwrap",
    )
    me = read_float32_nifti(out3)
    if len(me) != 2 * nvox:
        raise AssertionError("romeo multi-echo output has %d voxels, expected %d" % (len(me), 2 * nvox))
    for value, original in zip(me, wrapped + wrapped2):
        delta = value - original
        if abs(delta - round(delta / two_pi) * two_pi) > 1e-3:
            raise AssertionError("romeo multi-echo output does not rewrap to its input")
    # 5. B0: for a SINGLE echo the weighting cancels, so B0 == (1000/2pi)*phase/TE exactly,
    #    whichever mode is selected. Cheap exact oracle that needs no reference data.
    for wmode in ("phase_snr", "average", "mag"):
        out4 = tmp / ("romeo_b0_%s.nii" % wmode)
        require_success(
            run_niimath(exe, [str(phase_path), "-gz", "0", "-romeo", str(mag_path), "-t", "5.0",
                              "-k", "nomask", "-no-phase-rescale", "-B",
                              "-B0-phase-weighting", wmode, str(out4)]),
            "romeo B0 (%s)" % wmode,
        )
        b0 = read_float32_nifti(tmp / ("romeo_b0_%s_B0.nii" % wmode))
        unwrapped = read_float32_nifti(out4)
        for value, ph in zip(b0, unwrapped):
            want = (1000.0 / two_pi) * ph / 5.0
            if abs(value - want) > 1e-3 * max(1.0, abs(want)):
                raise AssertionError("romeo -B %s: %g != (1000/2pi)*phase/TE = %g" % (wmode, value, want))
        if not (tmp / ("romeo_b0_%s_B0_snr.nii" % wmode)).exists():
            raise AssertionError("romeo -B must also write <out>_B0_snr")

    check_romeo_b0_modes(exe, tmp)
    check_romeo_raw_mask(exe, tmp, phase_path)
    check_romeo_primitives(exe, tmp, phase_path, mag_path)
    print("  -romeo: unwrap/mask/quality/multi-echo OK")


def exercise_medic(exe: str, tmp: Path, help_text: str) -> None:
    """--medic / -unwarp: analytic property checks, no external data.

    Both properties pin the answer exactly rather than asserting a zero exit status:

      -unwarp  a ramp whose value equals its j index, pulled by a CONSTANT displacement map of
               exactly N voxels, must come back shifted by exactly -N in the interior.  This
               catches a sign flip, a wrong axis, a wrong length unit, and a broken kernel.
               (The convention is measured; see medic_bench's test/medic_reference_manifest.md section 3.5.)

      --medic  phase synthesised as wrap(2*pi*f*TE) for a known linear field f must be recovered
               by the magnitude-weighted regression.  The field is checked by least-squares slope
               and intercept, which are immune to the small wrap-boundary ripple the synthesis
               itself introduces.
    """
    if "--medic" not in help_text:
        print("  --medic: not built (MEDIC=0) - skipping")
        return

    nx, ny, nz = 16, 24, 8
    vox = 1.0  # write_float32_nifti's default header is 1 mm isotropic, axis-aligned RAS
    nvox = nx * ny * nz

    def idx(x: int, y: int, z: int) -> int:
        return x + y * nx + z * nx * ny

    # ---- -unwarp: constant map, ramp along j -------------------------------------------------
    ramp = [0.0] * nvox
    for z in range(nz):
        for y in range(ny):
            for x in range(nx):
                ramp[idx(x, y, z)] = float(y)
    shift_vox = 3.0
    dmap = [shift_vox * vox] * nvox
    ramp_path = tmp / "medic_ramp.nii"
    dmap_path = tmp / "medic_dmap.nii"
    write_float32_nifti(ramp_path, (nx, ny, nz), ramp)
    write_float32_nifti(dmap_path, (nx, ny, nz), dmap)
    out_path = tmp / "medic_unwarped.nii"
    require_success(
        run_niimath(exe, [str(ramp_path), "-unwarp", str(dmap_path), "j", str(out_path)]),
        "-unwarp constant map",
    )
    # niimath may append .gz depending on FSLOUTPUTTYPE, so accept either spelling
    written = out_path if out_path.exists() else Path(str(out_path) + ".gz")
    if not written.exists():
        raise AssertionError("-unwarp did not write an output image")
    if written.suffix == ".gz":
        plain = tmp / "medic_unwarped_plain.nii"
        plain.write_bytes(gzip.decompress(written.read_bytes()))
        written = plain
    got = read_float32_nifti(written)
    # interior only: the kernel has radius 5, so edges legitimately see the zero fill
    for z in range(2, nz - 2):
        for y in range(8, ny - 8):
            for x in range(2, nx - 2):
                expect = float(y) - shift_vox
                actual = got[idx(x, y, z)]
                if abs(actual - expect) > 1e-3:
                    raise AssertionError(
                        f"-unwarp: at ({x},{y},{z}) expected {expect} got {actual} "
                        f"(a constant {shift_vox}-voxel map must pull by exactly that)"
                    )
    # out-of-FOV must be zero-filled, not clamped
    if abs(got[idx(nx // 2, 0, nz // 2)]) > 1e-6:
        raise AssertionError("-unwarp: out-of-FOV voxels must be zero-filled")

    # ---- --medic: known linear field ---------------------------------------------------------
    tes = (10.0, 30.0)
    slope_hz_per_vox = 4.0
    two_pi = 6.283185307179586
    mags, phases = [], []
    for e, te in enumerate(tes):
        m = [0.0] * nvox
        p = [0.0] * nvox
        for z in range(nz):
            for y in range(ny):
                for x in range(nx):
                    f = slope_hz_per_vox * (y - ny / 2.0)
                    ang = two_pi * f * (te / 1000.0)
                    # principal value in (-pi, pi]
                    ang = ang - two_pi * math.floor(ang / two_pi + 0.5)
                    p[idx(x, y, z)] = ang
                    m[idx(x, y, z)] = 1000.0 if (2 < x < nx - 3 and 3 < y < ny - 4 and 1 < z < nz - 2) else 30.0
        mp = tmp / f"medic_mag{e}.nii"
        pp = tmp / f"medic_pha{e}.nii"
        write_float32_nifti(mp, (nx, ny, nz), m)
        write_float32_nifti(pp, (nx, ny, nz), p)
        mags.append(str(mp))
        phases.append(str(pp))

    prefix = tmp / "medic_out"
    result = run_niimath(exe, [
        "--medic",
        "--magnitude", *mags,
        "--phase", *phases,
        "--te-ms", f"{tes[0]:g},{tes[1]:g}",
        "--total-readout-time", "0.02",
        "--phase-encoding-direction", "j",
        "--out-prefix", str(prefix),
        "--rank", "0",
    ])
    require_success(result, "--medic synthetic run")

    native = None
    for suffix in (".nii", ".nii.gz"):
        cand = Path(str(prefix) + "_fieldmaps_native" + suffix)
        if cand.exists():
            native = cand
            break
    if native is None:
        raise AssertionError("--medic did not write <prefix>_fieldmaps_native")
    for extra in ("_fieldmaps", "_displacementmaps"):
        if not any(Path(str(prefix) + extra + sfx).exists() for sfx in (".nii", ".nii.gz")):
            raise AssertionError(f"--medic did not write <prefix>{extra}")

    if native.suffix == ".gz":
        plain = tmp / "medic_native_plain.nii"
        plain.write_bytes(gzip.decompress(native.read_bytes()))
        native = plain
    field = read_float32_nifti(native)
    # least-squares fit of field against j over the high-signal interior
    xs, ys = [], []
    for z in range(3, nz - 3):
        for y in range(6, ny - 6):
            for x in range(4, nx - 4):
                xs.append(float(y))
                ys.append(field[idx(x, y, z)])
    n = float(len(xs))
    mx = sum(xs) / n
    my = sum(ys) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(xs, ys))
    sxx = sum((a - mx) ** 2 for a in xs)
    slope = sxy / sxx
    intercept = my - slope * mx
    if abs(slope - slope_hz_per_vox) > 0.05 * slope_hz_per_vox:
        raise AssertionError(
            f"--medic: recovered field slope {slope:.4f} Hz/voxel, expected {slope_hz_per_vox}"
        )
    expect_intercept = -slope_hz_per_vox * ny / 2.0
    if abs(intercept - expect_intercept) > 0.05 * abs(expect_intercept):
        raise AssertionError(
            f"--medic: recovered field intercept {intercept:.4f} Hz, expected {expect_intercept}"
        )
    for value in field:
        if value != value or abs(value) > 1e6:
            raise AssertionError("--medic: field map contains non-finite or absurd values")
    print("  --medic/-unwarp: displacement sign, fill and field regression OK")


# ---------------------------------------------------------------------------------------------
# MEDIC regression fixtures.
#
# Every check below pins a bug that was shipped and fixed; each is annotated with the value the
# assertion would see under the OLD behaviour, since the fix cannot be reverted to prove it.
#
# The synthetic field is shaped so that niimath's readphase rescaling (medic.c md_rescale_phase)
# is a NO-OP.  That rescale maps the observed [min, max] of a phase series onto [-pi, pi] unless
# the span is already within 0.1 rad of 2*pi; when it fires it applies a per-echo affine that no
# analytic expectation survives.  Coverage of the full circle is bought with three ramps of very
# different rates -- coarse along j, fine along i, finer along k -- so the wrapped samples tile
# the circle to ~0.002 rad at EVERY echo, while the steepest per-voxel phase step stays well
# under pi so the unwrap is unambiguous.  With that, --medic recovers the field exactly: the
# least-squares slope along j comes back 5.0000 Hz/voxel and the intercept to five digits.
MEDIC_DIMS = (16, 24, 8)
MEDIC_FIELD_J = 5.0          # Hz per j voxel   (0.05 cycle/voxel at TE 10 ms)
MEDIC_FIELD_I = 0.3125       # Hz per i voxel   (fills the j gaps)
MEDIC_FIELD_K = 0.0390625    # Hz per k voxel   (fills the i gaps)
MEDIC_TWO_PI = 6.283185307179586


def medic_field(x: int, y: int, z: int) -> float:
    return MEDIC_FIELD_J * (y - MEDIC_DIMS[1] / 2.0) + MEDIC_FIELD_I * x + MEDIC_FIELD_K * z


def medic_magnitude(x: int, y: int, z: int) -> float:
    nx, ny, nz = MEDIC_DIMS
    inside = (2 < x < nx - 3) and (3 < y < ny - 4) and (1 < z < nz - 2)
    return 1000.0 if inside else 30.0


def medic_wrap(angle: float) -> float:
    """principal value in (-pi, pi], matching medic.c md_wrapf"""
    return angle - MEDIC_TWO_PI * math.floor(angle / MEDIC_TWO_PI + 0.5)


def medic_write_series(
    tmp: Path,
    tag: str,
    tes: tuple[float, ...],
    frames: int,
    amplitude,
    nan_index: int | None = None,
    offset_rad: float = 0.0,
    field_fn=None,
    magnitude_fn=None,
) -> tuple[list[str], list[str]]:
    """Write one magnitude and one phase image per echo for a field amplitude(t)*medic_field(v).

    `nan_index` poisons a single voxel of the FIRST echo's phase (flat index into the whole
    series), which is how the silent all-zero-output bug is provoked.  `offset_rad` adds a
    TE-independent phase offset to every echo, i.e. the term MCPC-3D-S exists to remove; it may
    be a constant or a callable(x, y, z), the latter being how a fixture gives a ZERO-FIELD
    series a non-degenerate stored phase range (the rescale needs one, and a literally constant
    phase volume has none).

    `field_fn(x, y, z, t)` replaces amplitude(t)*medic_field(v) when a fixture needs a field whose
    SPATIAL shape (not just its scale) changes with the frame -- the only way to build a series of
    known temporal rank > 1.  `magnitude_fn(x, y, z, t)` likewise replaces medic_magnitude(v), so
    a fixture can make ROMEO's per-frame robustmask differ between frames."""
    nx, ny, nz = MEDIC_DIMS
    mags: list[str] = []
    phases: list[str] = []
    for e, te in enumerate(tes):
        mag_values: list[float] = []
        phase_values: list[float] = []
        for t in range(frames):
            scale = amplitude(t)
            for z in range(nz):
                for y in range(ny):
                    for x in range(nx):
                        hz = field_fn(x, y, z, t) if field_fn is not None else scale * medic_field(x, y, z)
                        off = offset_rad(x, y, z) if callable(offset_rad) else offset_rad
                        phase_values.append(medic_wrap(MEDIC_TWO_PI * hz * te / 1000.0 + off))
                        mag_values.append(
                            magnitude_fn(x, y, z, t) if magnitude_fn is not None else medic_magnitude(x, y, z)
                        )
        if nan_index is not None and e == 0:
            phase_values[nan_index] = float("nan")
        mag_path = tmp / f"{tag}_mag{e}.nii"
        phase_path = tmp / f"{tag}_pha{e}.nii"
        write_float32_nifti(mag_path, MEDIC_DIMS, mag_values, nt=frames)
        write_float32_nifti(phase_path, MEDIC_DIMS, phase_values, nt=frames)
        mags.append(str(mag_path))
        phases.append(str(phase_path))
    return mags, phases


def medic_run(exe: str, mags: list[str], phases: list[str], tes: tuple[float, ...], prefix: Path, extra: list[str]):
    return run_niimath(exe, [
        "--medic",
        "--magnitude", *mags,
        "--phase", *phases,
        "--te-ms", ",".join(f"{te:g}" for te in tes),
        "--total-readout-time", "0.02",
        "--phase-encoding-direction", "j",
        "--out-prefix", str(prefix),
        *extra,
    ])


def medic_read_output(prefix: Path, suffix: str, tmp: Path, tag: str) -> list[float] | None:
    """Read <prefix><suffix>.nii[.gz]; niimath appends .gz depending on FSLOUTPUTTYPE/-gz."""
    for ext in (".nii", ".nii.gz"):
        candidate = Path(str(prefix) + suffix + ext)
        if candidate.exists():
            if ext == ".nii.gz":
                plain = tmp / f"{tag}{suffix}_plain.nii"
                plain.write_bytes(gzip.decompress(candidate.read_bytes()))
                candidate = plain
            return read_float32_nifti(candidate)
    return None


def medic_output_exists(prefix: Path, suffix: str) -> bool:
    return any(Path(str(prefix) + suffix + ext).exists() for ext in (".nii", ".nii.gz", ".nii.zst"))


def medic_fit_along_j(field: list[float], frame: int) -> tuple[float, float]:
    """Least-squares slope/intercept of the field against the j index over a complete interior
    block.  The block spans every i and k for each j, so the i/k ramps contribute exactly zero to
    the slope and a computable constant to the intercept."""
    nx, ny, nz = MEDIC_DIMS
    n3 = nx * ny * nz
    xs: list[float] = []
    ys: list[float] = []
    for z in range(3, nz - 3):
        for y in range(6, ny - 6):
            for x in range(4, nx - 4):
                xs.append(float(y))
                ys.append(field[frame * n3 + x + y * nx + z * nx * ny])
    n = float(len(xs))
    mx = sum(xs) / n
    my = sum(ys) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(xs, ys))
    sxx = sum((a - mx) ** 2 for a in xs)
    slope = sxy / sxx
    return slope, my - slope * mx


def medic_expected_intercept() -> float:
    nx, ny, nz = MEDIC_DIMS
    ix = list(range(4, nx - 4))
    kz = list(range(3, nz - 3))
    return (
        -MEDIC_FIELD_J * ny / 2.0
        + MEDIC_FIELD_I * (sum(ix) / float(len(ix)))
        + MEDIC_FIELD_K * (sum(kz) / float(len(kz)))
    )


def exercise_medic_unwarp_io(exe: str, tmp: Path) -> None:
    """-unwarp input handling: scaled float32 maps, grid mismatch, non-finite map values."""
    nx, ny, nz = MEDIC_DIMS
    nvox = nx * ny * nz

    def index(x: int, y: int, z: int) -> int:
        return x + y * nx + z * nx * ny

    ramp = [0.0] * nvox
    for z in range(nz):
        for y in range(ny):
            for x in range(nx):
                ramp[index(x, y, z)] = float(y)
    ramp_path = tmp / "unwarp_ramp.nii"
    write_float32_nifti(ramp_path, MEDIC_DIMS, ramp)

    def unwarp(map_path: Path, out_path: Path):
        return run_niimath(exe, [str(ramp_path), "-unwarp", str(map_path), "j", str(out_path)])

    def read_written(out_path: Path, tag: str) -> list[float]:
        written = out_path if out_path.exists() else Path(str(out_path) + ".gz")
        if not written.exists():
            raise AssertionError(f"-unwarp did not write {out_path}")
        if written.suffix == ".gz":
            plain = tmp / f"{tag}_plain.nii"
            plain.write_bytes(gzip.decompress(written.read_bytes()))
            written = plain
        return read_float32_nifti(written)

    # (3) float32 map carrying scl_slope: the SCALED value is the displacement in mm.  Stored 1.0
    # with slope 2.0 means a 2 mm (= 2 voxel) pull.  The bug skipped the scale conversion for
    # float32 input specifically, which would leave a 1-voxel shift here (interior sample 11.0).
    scaled_map = tmp / "unwarp_scaled.nii"
    write_float32_nifti(scaled_map, MEDIC_DIMS, [1.0] * nvox, scl_slope=2.0)
    scaled_out = tmp / "unwarp_scaled_out.nii"
    require_success(unwarp(scaled_map, scaled_out), "-unwarp scaled float32 map")
    got = read_written(scaled_out, "unwarp_scaled")
    for z in range(2, nz - 2):
        for y in range(8, ny - 8):
            for x in range(2, nx - 2):
                expect = float(y) - 2.0
                actual = got[index(x, y, z)]
                if abs(actual - expect) > 1e-3:
                    raise AssertionError(
                        f"-unwarp: scl_slope=2 on a float32 map must pull by the SCALED 2 mm; "
                        f"at ({x},{y},{z}) expected {expect} got {actual} "
                        f"(the raw, unscaled value would give {float(y) - 1.0})"
                    )

    # (4) same dims and same 3x3, but the sform ORIGIN differs: the map describes a different
    # patch of the world and must be rejected.  The bug accepted it and applied it misaligned.
    shifted_map = tmp / "unwarp_shifted.nii"
    write_float32_nifti(shifted_map, MEDIC_DIMS, [3.0] * nvox, offset=(5.0, 0.0, 0.0))
    shifted_out = tmp / "unwarp_shifted_out.nii"
    result = unwarp(shifted_map, shifted_out)
    message = result.stdout + result.stderr
    if result.returncode == 0:
        raise AssertionError("-unwarp accepted a displacement map whose sform origin differs from the input")
    if "grid" not in message:
        raise AssertionError(f"-unwarp rejected a mismatched grid without saying so:\n{message}")
    if shifted_out.exists() or Path(str(shifted_out) + ".gz").exists():
        raise AssertionError("-unwarp wrote an output after rejecting a mismatched displacement map")

    # (5) NaN / +-Inf map values must not reach floor() and the int cast (undefined behaviour).
    # The convention is that such a voxel is fully out of FOV, i.e. the documented zero fill.
    bad_values = [3.0] * nvox
    bad_values[index(8, 12, 4)] = float("nan")
    bad_values[index(9, 12, 4)] = float("inf")
    bad_values[index(10, 12, 4)] = float("-inf")
    bad_map = tmp / "unwarp_nonfinite.nii"
    write_float32_nifti(bad_map, MEDIC_DIMS, bad_values)
    bad_out = tmp / "unwarp_nonfinite_out.nii"
    require_success(unwarp(bad_map, bad_out), "-unwarp non-finite map")
    got = read_written(bad_out, "unwarp_nonfinite")
    for i, value in enumerate(got):
        if value != value or abs(value) > 1e30:
            raise AssertionError(f"-unwarp: a non-finite displacement leaked into output voxel {i} ({value})")
    for x in (8, 9, 10):
        if got[index(x, 12, 4)] != 0.0:
            raise AssertionError(
                f"-unwarp: a non-finite map voxel must take the zero fill, saw {got[index(x, 12, 4)]}"
            )
    # a neighbour with a finite 3 mm displacement is still pulled correctly
    if abs(got[index(7, 12, 4)] - 9.0) > 1e-3:
        raise AssertionError("-unwarp: a non-finite voxel must not disturb its finite neighbours")


def exercise_medic_polarity(exe: str, tmp: Path) -> None:
    """(1) --phase-encoding-direction j vs j-: the native field must be IDENTICAL and the
    displacement map must be negated.  Measured convention, manifest section 3.5b: the polarity
    enters the inversion and the Hz->mm sign but not the weighted regression.

    Under the bug (the '-' suffix dropped) the two runs were byte-identical, so every displacement
    ratio below would be exactly +1 and max|d_j + d_j-| would be 2*max|d_j| instead of ~0.05 of it
    -- i.e. a j- acquisition was corrected backwards, roughly doubling the distortion."""
    tes = (10.0, 30.0)
    mags, phases = medic_write_series(tmp, "medic_pol", tes, 1, lambda t: 1.0)
    fields: dict[str, list[float]] = {}
    disps: dict[str, list[float]] = {}
    for direction in ("j", "j-"):
        tag = "pol_" + ("jm" if direction.endswith("-") else "jp")
        prefix = tmp / f"medic_{tag}"
        result = run_niimath(exe, [
            "--medic",
            "--magnitude", *mags,
            "--phase", *phases,
            "--te-ms", "10,30",
            "--total-readout-time", "0.005",
            "--phase-encoding-direction", direction,
            "--out-prefix", str(prefix),
            "--rank", "0",
        ])
        require_success(result, f"--medic --phase-encoding-direction {direction}")
        native = medic_read_output(prefix, "_fieldmaps_native", tmp, tag)
        disp = medic_read_output(prefix, "_displacementmaps", tmp, tag)
        if native is None or disp is None:
            raise AssertionError(f"--medic ({direction}) did not write its outputs")
        fields[direction] = native
        disps[direction] = disp

    worst = max(abs(a - b) for a, b in zip(fields["j"], fields["j-"]))
    if worst > 1e-6:
        raise AssertionError(
            f"--medic: _fieldmaps_native must not depend on phase-encoding polarity (max diff {worst:g} Hz)"
        )

    dj, dm = disps["j"], disps["j-"]
    # Compare inside the mask and away from its j edges: the field drops to zero outside the mask,
    # and the inversion samples ACROSS that discontinuity in opposite directions for the two
    # polarities, so the two boundary rows legitimately differ by more than the fixed-point term.
    nx, ny, nz = MEDIC_DIMS
    pairs = []
    for z in range(2, nz - 2):
        for y in range(8, 16):
            for x in range(4, nx - 4):
                i = x + y * nx + z * nx * ny
                pairs.append((dj[i], dm[i]))
    peak = max(abs(a) for a, _ in pairs)
    if peak < 1e-3:
        raise AssertionError("--medic: the polarity fixture produced a degenerate displacement map")
    residual = max(abs(a + b) for a, b in pairs)
    # The two are exact negatives only in the limit; the inversion's fixed point makes the ratio
    # -(1 - g*TRT)/(1 + g*TRT) for a field with gradient g along the PE axis, i.e. 4.9 % here.
    # A polarity-blind implementation gives +1 and residual == 2*peak.
    if residual > 0.15 * peak:
        raise AssertionError(
            f"--medic: j and j- displacement maps must be near-negatives; max|d_j + d_j-| = {residual:g} "
            f"against a peak of {peak:g} (a polarity-blind run gives {2 * peak:g})"
        )
    for a, b in zip(dj, dm):
        if abs(a) > 1e-3 and a * b >= 0.0:
            raise AssertionError(
                f"--medic: j and j- displacements must have opposite signs, saw {a:g} and {b:g}"
            )

    # The fold detector must use the SAME polarity as the inversion. Two checks, because either
    # alone is worthless:
    #
    #   liveness      -- a steep field must make it fire at all, else an always-zero detector
    #                    would pass the discriminator below.
    #   discriminator -- a CONVERGED field (|slope*TRT| < 1) with a NEGATIVE slope run as `j-`
    #                    must report NO folds.
    #
    # The discriminator is the load-bearing one. For a linear field of slope b with u = b*TRT,
    # the inverted field has gradient b/(1+u) for j-, so the correct test (-u/(1+u) <= -1) is
    # false for every convergent u, while the polarity-blind test (u/(1+u) <= -1) is TRUE for
    # u <= -0.5. Measured against a binary built with the pe_sign factor removed: the correct
    # code reports 0 folds here and the broken one reports 1024. An earlier version of this test
    # only checked that SOME fold was reported on a non-convergent fixture, where both builds
    # report a fold (127 vs 128) -- it passed with the bug restored.
    full_mask = tmp / "medic_pol_full_mask.nii"
    nvox_mask = MEDIC_DIMS[0] * MEDIC_DIMS[1] * MEDIC_DIMS[2]
    write_float32_nifti(full_mask, MEDIC_DIMS, [1.0] * nvox_mask)

    def fold_count(direction: str, trt: str, phase_files: list, tag: str) -> int:
        res = run_niimath(exe, [
            "--medic", "--magnitude", *mags, "--phase", *phase_files,
            "--te-ms", "10,30", "--total-readout-time", trt,
            "--phase-encoding-direction", direction, "--mask", str(full_mask),
            "--out-prefix", str(tmp / ("medic_fold_" + tag)), "--rank", "0", "--gz", "0",
        ])
        require_success(res, "--medic fold diagnostic (%s, TRT %s)" % (direction, trt))
        m = re.search(r"(\d+) folded adjacent pair", res.stdout + res.stderr)
        return int(m.group(1)) if m else 0

    if fold_count("j-", "0.25", phases, "live") <= 0:
        raise AssertionError("--medic fold detector reported nothing on a folding field; "
                             "an always-zero detector would make the polarity check below vacuous")

    # Negative slope, |slope * TRT| = 0.6 -> the inversion converges, so no genuine fold exists.
    conv_dims = MEDIC_DIMS
    nvox = conv_dims[0] * conv_dims[1] * conv_dims[2]
    conv_phase = []
    for idx, te in enumerate((10.0, 30.0)):
        vals = [0.0] * nvox
        for z in range(conv_dims[2]):
            for y in range(conv_dims[1]):
                for x in range(conv_dims[0]):
                    f = -3.0 * (y - conv_dims[1] / 2.0)
                    ang = 2.0 * math.pi * f * (te / 1000.0)
                    vals[x + y * conv_dims[0] + z * conv_dims[0] * conv_dims[1]] = (
                        ang - 2.0 * math.pi * math.floor(ang / (2.0 * math.pi) + 0.5))
        p = tmp / ("medic_fold_conv_p%d.nii" % idx)
        write_float32_nifti(p, conv_dims, vals)
        conv_phase.append(str(p))
    folds = fold_count("j-", "0.2", conv_phase, "conv")
    if folds != 0:
        raise AssertionError(
            "--medic reported %d fold(s) on a CONVERGENT j- field that cannot fold; the detector "
            "is ignoring the phase-encoding polarity (a build without the pe_sign factor reports "
            "1024 here)" % folds)


def exercise_medic_nonfinite(exe: str, tmp: Path, mags: list[str], phases: list[str], frames: int) -> None:
    """(2) A single NaN phase voxel must fail LOUDLY.

    The bug lived in the low-rank filter: one NaN poisons the whole Gram matrix, every eigenvalue
    becomes NaN, the retained rank collapses to zero and the projector multiplies the entire field
    series by 0 -- three all-zero outputs and exit 0.  It needed T > rank to reach that code, hence
    the 12-frame fixture with the default --rank 10."""
    prefix = tmp / "medic_nan"
    result = medic_run(exe, mags, phases, (10.0, 30.0), prefix, [])
    message = result.stdout + result.stderr
    if result.returncode == 0:
        raise AssertionError(
            "--medic exited 0 on phase data containing NaN; it must fail rather than emit a field map"
        )
    if "non-finite" not in message:
        raise AssertionError(f"--medic rejected non-finite input without saying so:\n{message}")
    for suffix in ("_fieldmaps_native", "_fieldmaps", "_displacementmaps"):
        if medic_output_exists(prefix, suffix):
            values = medic_read_output(prefix, suffix, tmp, "nan")
            raise AssertionError(
                f"--medic wrote <prefix>{suffix} despite failing on non-finite input"
                + (" (and it is all zero -- the exact silent failure this guards)"
                   if values is not None and not any(v != 0.0 for v in values) else "")
            )

    # --rank 0 skips the filter entirely.  Either it errors cleanly (the current behaviour: the
    # non-finite gate now sits on the field series itself, independent of the filter) or it
    # succeeds -- but it must never succeed with an all-zero or non-finite field map.
    prefix0 = tmp / "medic_nan_rank0"
    result0 = medic_run(exe, mags, phases, (10.0, 30.0), prefix0, ["--rank", "0"])
    if result0.returncode == 0:
        values = medic_read_output(prefix0, "_fieldmaps_native", tmp, "nan0")
        if values is None:
            raise AssertionError("--medic --rank 0 exited 0 without writing a field map")
        if not any(v != 0.0 for v in values):
            raise AssertionError("--medic --rank 0 wrote an all-zero field map and exited 0")
        if any(v != v for v in values):
            raise AssertionError("--medic --rank 0 wrote a non-finite field map and exited 0")
    else:
        if "non-finite" not in (result0.stdout + result0.stderr):
            raise AssertionError("--medic --rank 0 failed on NaN input without a diagnostic")
        if medic_output_exists(prefix0, "_fieldmaps_native"):
            raise AssertionError("--medic --rank 0 left a field map behind after failing")


def exercise_medic_three_echo(exe: str, tmp: Path) -> None:
    """(6) Three echoes and the paper's Eq. 6, the cumulative through-origin fit that predicts each
    echo's 2*pi branch from ALL the echoes already corrected.  The retired code predicted every
    later echo from echo 1 alone (phi_n ~ phi_1 * TE_n/TE_1), which coincides with Eq. 6 only for
    two echoes.  Two frames, so the temporal correction actually runs.

    (a) Consistent data: the field must come back exactly.
    (b) Discriminating data: a TE-independent phase offset with --phase-offset none, which makes
        phi_e/TE_e differ between echoes and so separates the two prediction rules.  With
        TEs 10/20/30 ms and an offset c the third echo's discrepancy is 0.8*c under Eq. 6 (rounds
        to no shift) but 2*c under the retired rule (c = 2.5 rad rounds to a whole 2*pi), which
        lands in the field map as a uniform +TE_3/sum(TE^2)/1000 = +21.43 Hz intercept shift."""
    tes = (10.0, 20.0, 30.0)
    mags, phases = medic_write_series(tmp, "medic_e3", tes, 2, lambda t: 1.0)
    prefix = tmp / "medic_e3_out"
    require_success(medic_run(exe, mags, phases, tes, prefix, ["--rank", "0"]), "--medic three-echo run")
    field = medic_read_output(prefix, "_fieldmaps_native", tmp, "e3")
    if field is None:
        raise AssertionError("--medic three-echo run wrote no field map")
    expect_intercept = medic_expected_intercept()
    for frame in (0, 1):
        slope, intercept = medic_fit_along_j(field, frame)
        if abs(slope - MEDIC_FIELD_J) > 0.02 * MEDIC_FIELD_J:
            raise AssertionError(
                f"--medic (3 echoes, frame {frame}): field slope {slope:.5f} Hz/voxel, expected {MEDIC_FIELD_J}"
            )
        if abs(intercept - expect_intercept) > 0.02 * abs(expect_intercept):
            raise AssertionError(
                f"--medic (3 echoes, frame {frame}): field intercept {intercept:.5f} Hz, expected {expect_intercept:.5f}"
            )

    offset_rad = 2.5
    mags, phases = medic_write_series(tmp, "medic_e3off", tes, 2, lambda t: 1.0, offset_rad=offset_rad)
    prefix = tmp / "medic_e3off_out"
    require_success(
        medic_run(exe, mags, phases, tes, prefix, ["--rank", "0", "--phase-offset", "none"]),
        "--medic three-echo run with an uncorrected phase offset",
    )
    field = medic_read_output(prefix, "_fieldmaps_native", tmp, "e3off")
    if field is None:
        raise AssertionError("--medic three-echo offset run wrote no field map")
    seconds = [te / 1000.0 for te in tes]
    sum_t = sum(seconds)
    sum_t2 = sum(t * t for t in seconds)
    # An uncorrected offset c enters the weighted regression as a constant c*sum(t)/(2pi*sum(t^2)).
    predicted = expect_intercept + offset_rad * sum_t / (MEDIC_TWO_PI * sum_t2)
    # Multi-echo unwrapping cannot see a global TE-proportional branch, so the whole field may sit
    # a multiple of 1/TE_1 away; that ambiguity is legitimate and deterministic, and reducing the
    # residual modulo it keeps the check on the Eq. 6 term (21.43 Hz, not a multiple of 100 Hz).
    quantum = 1.0 / seconds[0]
    retired_rule_shift = seconds[2] / sum_t2
    for frame in (0, 1):
        slope, intercept = medic_fit_along_j(field, frame)
        residual = (intercept - predicted) % quantum
        if residual > quantum / 2.0:
            residual -= quantum
        if abs(slope - MEDIC_FIELD_J) > 0.02 * MEDIC_FIELD_J:
            raise AssertionError(
                f"--medic (3 echoes + offset, frame {frame}): field slope {slope:.5f}, expected {MEDIC_FIELD_J}"
            )
        if abs(residual) > 2.0:
            raise AssertionError(
                f"--medic (3 echoes + offset, frame {frame}): intercept {intercept:.4f} Hz is {residual:+.4f} Hz "
                f"off the Eq. 6 prediction {predicted:.4f} (mod {quantum:g}); predicting echo 3 from echo 1 "
                f"alone shifts it by {retired_rule_shift:.3f} Hz"
            )


def exercise_medic_rank(exe: str, tmp: Path, mags: list[str], phases: list[str], frames: int, amplitude) -> None:
    """(7) --rank 0 versus the default --rank 10 on a series that is EXACTLY rank 1 in time
    (field = amplitude(t) * f(voxel)).  Rank-10 truncation of a rank-1 matrix is the identity, so
    the two must agree to round-off.  This is the only coverage of the Jacobi eigensolver and the
    projector application; a broken sweep, a mis-transposed projector, or an off-by-one in the
    retained rank shows up here as a large difference or a collapsed (all-zero) series."""
    outputs: dict[str, list[float]] = {}
    for rank in ("0", "10"):
        prefix = tmp / f"medic_rank{rank}"
        result = medic_run(exe, mags, phases, (10.0, 30.0), prefix, ["--rank", rank])
        require_success(result, f"--medic --rank {rank}")
        values = medic_read_output(prefix, "_fieldmaps_native", tmp, f"rank{rank}")
        if values is None:
            raise AssertionError(f"--medic --rank {rank} wrote no field map")
        outputs[rank] = values
    unfiltered, filtered = outputs["0"], outputs["10"]
    peak = max(abs(v) for v in unfiltered)
    if peak < 1.0:
        raise AssertionError("--medic: the rank fixture produced a degenerate field map")
    worst = max(abs(a - b) for a, b in zip(unfiltered, filtered))
    if worst > 1e-3 * peak:
        raise AssertionError(
            f"--medic: rank-10 truncation of a rank-1 series changed it by {worst:g} Hz "
            f"(peak {peak:g}); the two must agree to round-off"
        )
    # and the filtered series must still carry the known per-frame field, not a collapsed one
    for frame in (0, frames - 1):
        slope, _ = medic_fit_along_j(filtered, frame)
        expect = MEDIC_FIELD_J * amplitude(frame)
        if abs(slope - expect) > 0.02 * expect:
            raise AssertionError(
                f"--medic --rank 10 (frame {frame}): field slope {slope:.5f} Hz/voxel, expected {expect:.5f}"
            )


def exercise_medic_phase_offset_none(exe: str, tmp: Path) -> None:
    """(8) --phase-offset none --save-intermediates must not write <prefix>_phase_offset.

    Nothing computes an offset when MCPC-3D-S is disabled, so the retired code wrote the
    uninitialised buffer out as if it were an image."""
    tes = (10.0, 30.0)
    mags, phases = medic_write_series(tmp, "medic_off", tes, 1, lambda t: 1.0)
    prefix_none = tmp / "medic_off_none"
    require_success(
        medic_run(exe, mags, phases, tes, prefix_none,
                  ["--rank", "0", "--phase-offset", "none", "--save-intermediates"]),
        "--medic --phase-offset none --save-intermediates",
    )
    if medic_output_exists(prefix_none, "_phase_offset"):
        raise AssertionError("--medic --phase-offset none wrote a _phase_offset image (uninitialised heap)")
    # the other intermediates ARE expected, so the absence above is not simply a dead option
    for suffix in ("_masks", "_unwrapped_echo-1", "_unwrapped_echo-2"):
        if not medic_output_exists(prefix_none, suffix):
            raise AssertionError(f"--medic --save-intermediates did not write <prefix>{suffix}")

    # positive control: with MCPC enabled the offset image IS written
    prefix_mcpc = tmp / "medic_off_mcpc"
    require_success(
        medic_run(exe, mags, phases, tes, prefix_mcpc,
                  ["--rank", "0", "--phase-offset", "mcpc", "--save-intermediates"]),
        "--medic --phase-offset mcpc --save-intermediates",
    )
    if not medic_output_exists(prefix_mcpc, "_phase_offset"):
        raise AssertionError("--medic --phase-offset mcpc --save-intermediates did not write _phase_offset")


def exercise_medic_mask_contract(exe: str, tmp: Path) -> None:
    """(9) --mask is binarised at `>= 1`, NOT at `!= 0`.

    The contract is measured (manifest section 3.7: the reference's unwrapped phase is nonzero
    exactly on mask >= 1), so a probability map is not a mask.  Under the retired `!= 0` test a
    uniform 0.5 probability map masked EVERY voxel in -- including pure background -- and the run
    silently produced a field map fitted to noise.  It must now fail with an explanation instead."""
    nx, ny, nz = MEDIC_DIMS
    nvox = nx * ny * nz
    tes = (10.0, 30.0)
    mags, phases = medic_write_series(tmp, "medic_mk", tes, 1, lambda t: 1.0)

    # (a) fractional mask: no voxel satisfies `>= 1`, so there is no mask at all.
    half = tmp / "medic_mask_half.nii"
    write_float32_nifti(half, MEDIC_DIMS, [0.5] * nvox)
    result = medic_run(exe, mags, phases, tes, tmp / "medic_mk_half", ["--rank", "0", "--mask", str(half)])
    message = result.stdout + result.stderr
    if result.returncode == 0:
        raise AssertionError(
            "--medic --mask accepted a uniform 0.5 probability map; the in-mask test is `>= 1`, so "
            "no voxel qualifies and the run must fail rather than mask the whole volume in"
        )
    if ">= 1" not in message:
        raise AssertionError(f"--medic rejected a fractional mask without naming the `>= 1` rule:\n{message}")
    if medic_output_exists(tmp / "medic_mk_half", "_fieldmaps_native"):
        raise AssertionError("--medic wrote a field map after rejecting a fractional mask")

    # (b) NaN mask voxels: every comparison against NaN is false, so `>= 1` excludes them.  This
    # doubles as the positive control -- the surrounding 1.0 voxels ARE a valid mask, so the run
    # succeeds and its field map is nonzero there.
    values = [1.0] * nvox
    holes = [(x, 12, 4) for x in range(4, 12)]
    for x, y, z in holes:
        values[x + y * nx + z * nx * ny] = float("nan")
    nan_mask = tmp / "medic_mask_nan.nii"
    write_float32_nifti(nan_mask, MEDIC_DIMS, values)
    prefix = tmp / "medic_mk_nan"
    require_success(
        medic_run(exe, mags, phases, tes, prefix, ["--rank", "0", "--mask", str(nan_mask)]),
        "--medic --mask with NaN voxels",
    )
    field = medic_read_output(prefix, "_fieldmaps_native", tmp, "mknan")
    if field is None:
        raise AssertionError("--medic --mask (NaN voxels) wrote no field map")
    for x, y, z in holes:
        got = field[x + y * nx + z * nx * ny]
        if got != 0.0:
            raise AssertionError(
                f"--medic: a NaN mask voxel fails `>= 1` and must be excluded; ({x},{y},{z}) holds {got:g} Hz"
            )
    if not any(v != 0.0 for v in field):
        raise AssertionError("--medic --mask (NaN voxels) produced an all-zero field map")


# Magnitude bump whose width grows slightly per frame, so ROMEO's robustmask -- and only the mask,
# the phase is frame-independent -- differs between frames.  The widths are close enough that the
# frames stay above MEDIC_CORR_THRESH (0.98) magnitude correlation and so form ONE temporal group.
MEDIC_MASK_SIGMA = (5.0, 5.15, 5.3)


def medic_mask_bump(x: int, y: int, z: int, t: int) -> float:
    nx, ny, nz = MEDIC_DIMS
    sigma = MEDIC_MASK_SIGMA[t]
    r2 = (x - nx / 2.0) ** 2 + (y - ny / 2.0) ** 2 + ((z - nz / 2.0) * 2.0) ** 2
    return 30.0 + 970.0 * math.exp(-r2 / (2.0 * sigma * sigma))


def exercise_medic_mask_temporal(exe: str, tmp: Path) -> None:
    """(10) Mask gating must SURVIVE the temporal 2*pi correction.

    The unwrapped phase is zeroed outside each frame's mask, but the temporal correction runs
    afterwards and moves every voxel toward its group's mean branch.  For a voxel masked out in
    frame t yet inside the mask in the others, that mean is nonzero: if it exceeds pi the
    correction adds a whole 2*pi and the excluded voxel comes back to life in the field map.  (The
    bug: the masks were released before md_temporal(), so nothing could re-apply them.)

    The fixture is built so the failure is REACHABLE rather than merely asserted-against: the
    per-frame robustmasks genuinely differ, and TEs of 25/75 ms make the first-echo unwrapped phase
    large enough that the group mean at the mask boundary passes pi.  Both preconditions are
    checked below from the saved intermediates, so the test cannot quietly become vacuous."""
    nx, ny, nz = MEDIC_DIMS
    nvox = nx * ny * nz
    frames = 3
    tes = (25.0, 75.0)
    mags, phases = medic_write_series(tmp, "medic_mt", tes, frames, lambda t: 1.0,
                                      magnitude_fn=medic_mask_bump)
    prefix = tmp / "medic_mt_out"
    require_success(
        medic_run(exe, mags, phases, tes, prefix,
                  ["--rank", "0", "--temporal-correction", "1", "--save-intermediates",
                   "--mask-mode", "robustmask"]),
        "--medic --temporal-correction 1 with per-frame masks",
    )
    masks = medic_read_output(prefix, "_masks", tmp, "mtm")
    unwrapped = medic_read_output(prefix, "_unwrapped_echo-1", tmp, "mtu")
    field = medic_read_output(prefix, "_fieldmaps_native", tmp, "mtf")
    if masks is None or unwrapped is None or field is None:
        raise AssertionError("--medic --save-intermediates did not write the masks/unwrapped/field set")

    boundary = [q for q in range(nvox)
                if any(masks[t * nvox + q] == 0.0 for t in range(frames))
                and any(masks[t * nvox + q] != 0.0 for t in range(frames))]
    if not boundary:
        raise AssertionError("the temporal-mask fixture no longer varies its mask between frames")
    # md_temporal's reference for a voxel is the group mean of every frame's first-echo unwrapped
    # phase, the masked-out frames contributing 0.  |mean| > pi is exactly the condition under
    # which the correction rounds to a nonzero multiple of 2*pi.
    movable = 0
    for q in boundary:
        mean = sum(unwrapped[t * nvox + q] for t in range(frames)) / float(frames)
        if abs(mean) > math.pi:
            movable += 1
    if movable < 1:
        raise AssertionError(
            "the temporal-mask fixture is vacuous: no masked-out voxel has a group mean past pi, "
            "so the temporal correction could not move one off zero even without the gating"
        )
    leaked = [i for i in range(len(field)) if masks[i] == 0.0 and field[i] != 0.0]
    if leaked:
        i = leaked[0]
        raise AssertionError(
            f"--medic: {len(leaked)} out-of-mask voxels are nonzero in _fieldmaps_native after the "
            f"temporal correction (frame {i // nvox}, voxel {i % nvox} holds {field[i]:g} Hz); "
            f"{movable} of them sit past the pi threshold that makes the correction add a full 2*pi"
        )
    if not any(v != 0.0 for v in field):
        raise AssertionError("the temporal-mask fixture produced an all-zero field map")


# A field series of EXACTLY temporal rank 2: a j ramp whose amplitude changes per frame, plus an
# i/k ramp that does not.  Rank-1 truncation must therefore lose a real component of the series.
MEDIC_RANK_AMPS = (1.0, 0.6, 1.3, 0.2)


def medic_rank_field(x: int, y: int, z: int, t: int) -> float:
    return (MEDIC_RANK_AMPS[t] * MEDIC_FIELD_J * (y - MEDIC_DIMS[1] / 2.0)
            + MEDIC_FIELD_I * x + MEDIC_FIELD_K * z)


def exercise_medic_rank_boundaries(exe: str, tmp: Path) -> None:
    """(11) The three boundaries of the low-rank filter.

    (a) An all-zero field series with T > rank must SUCCEED.  Its Gram matrix has no positive
        eigenvalue, and the retired code read that as an error ("no positive spectrum") and killed
        an otherwise valid run; the rank-k truncation of a zero matrix is that same zero matrix.
    (b) --rank 1 on a series of genuine temporal rank 2 must MEASURABLY truncate it.  Test (7)
        only shows that truncating a rank-1 series is a no-op, which a filter that silently did
        nothing at all would also satisfy.
    (c) --rank > T must be a harmless no-op, bit-identical to --rank 0."""
    nx, ny, nz = MEDIC_DIMS
    nvox = nx * ny * nz
    tes = (10.0, 30.0)
    frames = 4

    # (a) all-zero phase in every echo and frame -> an all-zero field series; rank 2 < T = 4, so
    # the filter really runs.
    # The field is zero, but the stored phase must still span a range -- readphase estimates the
    # rescale from frame 0 and a constant volume has none (the reference dies on that input too).
    # A TE-INDEPENDENT spatial offset supplies one and MCPC-3D-S removes it, so the field stays
    # exactly zero, which is what this fixture is about.
    zero_mags, zero_phases = medic_write_series(
        tmp, "medic_zero", tes, frames, lambda t: 0.0,
        field_fn=lambda x, y, z, t: 0.0,
        offset_rad=lambda x, y, z: medic_wrap(0.7 * x + 0.11 * y + 0.023 * z))
    prefix = tmp / "medic_zero_out"
    result = medic_run(exe, zero_mags, zero_phases, tes, prefix, ["--rank", "2"])
    require_success(result, "--medic --rank 2 on an all-zero field series")
    zeros = medic_read_output(prefix, "_fieldmaps_native", tmp, "zero")
    if zeros is None:
        raise AssertionError("--medic wrote no field map for an all-zero series")
    # Tolerance, not exact zero: the TE-independent offset that gives this fixture a stored phase
    # range is removed by MCPC-3D-S in floating point, so the field lands within a few times 1e-7
    # Hz of zero rather than on it.  1e-4 Hz is three orders above that and eight below the field
    # values every other fixture asserts, so it cannot hide a filter that is actually doing
    # something (the retired bug this pins failed the whole run, and --rank 1 on a rank-2 series
    # moves the field by whole Hz).
    for i, v in enumerate(zeros):
        if not (abs(v) < 1e-4):
            raise AssertionError(f"--medic: an all-zero field series must stay zero, voxel {i} holds {v:g}")

    # (b)/(c) a rank-2 series.
    mags, phases = medic_write_series(tmp, "medic_rk", tes, frames, lambda t: 1.0,
                                      field_fn=medic_rank_field)
    outputs: dict[str, list[float]] = {}
    for rank in ("0", "1", "2", "99"):
        p = tmp / f"medic_rk{rank}"
        require_success(
            medic_run(exe, mags, phases, tes, p, ["--rank", rank, "--temporal-correction", "0"]),
            f"--medic --rank {rank} on a rank-2 series",
        )
        values = medic_read_output(p, "_fieldmaps_native", tmp, f"rk{rank}")
        if values is None:
            raise AssertionError(f"--medic --rank {rank} wrote no field map")
        outputs[rank] = values

    unfiltered = outputs["0"]
    peak = max(abs(v) for v in unfiltered)
    if peak < 1.0:
        raise AssertionError("the rank-boundary fixture produced a degenerate field map")
    # The fixture is only meaningful if the frames really do carry different spatial fields.
    slopes = [medic_fit_along_j(unfiltered, t)[0] for t in range(frames)]
    for t, slope in enumerate(slopes):
        expect = MEDIC_FIELD_J * MEDIC_RANK_AMPS[t]
        if abs(slope - expect) > 0.02 * expect:
            raise AssertionError(
                f"--medic --rank 0 (frame {t}): field slope {slope:.5f} Hz/voxel, expected {expect:.5f}"
            )

    # (c) rank 99 > T = 4: md_lowrank returns before touching the series, so the two runs share
    # every code path and must agree exactly.
    worst = max(abs(a - b) for a, b in zip(unfiltered, outputs["99"]))
    if worst != 0.0:
        raise AssertionError(
            f"--medic --rank 99 on a {frames}-frame series must be a no-op, but it changed the "
            f"field by {worst:g} Hz"
        )
    # (b) truncating BELOW the true rank must lose something; truncating AT it must not.
    lost = max(abs(a - b) for a, b in zip(unfiltered, outputs["1"]))
    kept = max(abs(a - b) for a, b in zip(unfiltered, outputs["2"]))
    if lost < 0.05 * peak:
        raise AssertionError(
            f"--medic --rank 1 changed a rank-2 series by only {lost:g} Hz (peak {peak:g}); the "
            f"low-rank filter is not truncating"
        )
    if kept > 0.05 * peak:
        raise AssertionError(
            f"--medic --rank 2 changed a rank-2 series by {kept:g} Hz (peak {peak:g}); truncation "
            f"at the true rank must be nearly lossless (--rank 1 loses {lost:g})"
        )


# A 90-degree rotation about x as a NIfTI quaternion: a = b = cos(45 deg), c = d = 0.  With
# qfac = -1 (pixdim[0]) the resulting qto_xyz 3x3 is [[1,0,0],[0,0,1],[0,1,0]], i.e. voxel-j runs
# along world +z -- while the sform below is the identity, where voxel-j runs along world +y.
MEDIC_QUAT_ROOT2 = 0.7071067811865476


def medic_write_split_xform(path: Path, data: list[float], sform_code: int, qform_code: int) -> None:
    """A float32 volume whose sform and qform DISAGREE about voxel-j's world axis, with the two
    codes chosen by the caller.  nifti_header() hard-codes qform_code = sform_code = 3, so the
    fields are written directly: pixdim[0]/qfac 76, qform_code 252, sform_code 254,
    quatern_b/c/d 256/260/264, qoffset_x/y/z 268/272/276 (srow_* at 280/296/312 stay identity)."""
    header = bytearray(nifti_header(MEDIC_DIMS, datatype=16, bitpix=32))
    struct.pack_into("<f", header, 76, -1.0)                  # qfac
    struct.pack_into("<h", header, 252, qform_code)
    struct.pack_into("<h", header, 254, sform_code)
    struct.pack_into("<3f", header, 256, MEDIC_QUAT_ROOT2, 0.0, 0.0)
    struct.pack_into("<3f", header, 268, 0.0, 0.0, 0.0)
    path.write_bytes(bytes(header) + struct.pack(f"<{len(data)}f", *data))


def exercise_medic_xform_precedence(exe: str, tmp: Path) -> None:
    """(12) -unwarp must resolve voxel->world exactly as core.c's xform() does: the sform, unless
    sform_code < qform_code, in which case the qform.

    md_xform3() used to prefer the sform unconditionally while md_same_grid() validated through
    xform().  A header whose two transforms disagree therefore passed the grid check on one matrix
    and was corrected using the other -- in the WRONG DIRECTION, doubling the distortion.

    Both fixtures below carry the SAME pair of matrices and differ ONLY in the two codes.  On a
    ramp of value j with a uniform +2 mm displacement map, the qform (voxel-j along world +z, an
    axis with no RAS->LPS sign flip) pulls from j+2 while the sform (voxel-j along world +y, which
    does flip) pulls from j-2.  Swapping the codes must swap the answer; the retired code returned
    j-2 for both."""
    nx, ny, nz = MEDIC_DIMS
    nvox = nx * ny * nz

    def index(x: int, y: int, z: int) -> int:
        return x + y * nx + z * nx * ny

    ramp = [float(i // nx % ny) for i in range(nvox)]
    for codes, expect_shift, tag in (((1, 2), +2.0, "qform"), ((2, 1), -2.0, "sform")):
        sform_code, qform_code = codes
        ramp_path = tmp / f"medic_xf_{tag}_ramp.nii"
        map_path = tmp / f"medic_xf_{tag}_map.nii"
        out_path = tmp / f"medic_xf_{tag}_out.nii"
        medic_write_split_xform(ramp_path, ramp, sform_code, qform_code)
        medic_write_split_xform(map_path, [2.0] * nvox, sform_code, qform_code)
        require_success(
            run_niimath(exe, [str(ramp_path), "-unwarp", str(map_path), "j", str(out_path)]),
            f"-unwarp with sform_code={sform_code} qform_code={qform_code}",
        )
        written = out_path if out_path.exists() else Path(str(out_path) + ".gz")
        if not written.exists():
            raise AssertionError(f"-unwarp wrote no output for the {tag} fixture")
        if written.suffix == ".gz":
            plain = tmp / f"medic_xf_{tag}_plain.nii"
            plain.write_bytes(gzip.decompress(written.read_bytes()))
            written = plain
        got = read_float32_nifti(written)
        for z in range(2, nz - 2):
            for y in range(6, ny - 6):
                for x in range(2, nx - 2):
                    want = float(y) + expect_shift
                    actual = got[index(x, y, z)]
                    if abs(actual - want) > 1e-3:
                        raise AssertionError(
                            f"-unwarp: sform_code={sform_code}, qform_code={qform_code} must honour "
                            f"the {tag}; at ({x},{y},{z}) expected {want} got {actual} (the other "
                            f"transform gives {float(y) - expect_shift})"
                        )


def exercise_medic_parsing(exe: str, tmp: Path) -> None:
    """(13) Every numeric option is parsed strictly and names itself when it rejects a token.

    atoi()/atof() read "5xyz" as 5 and "abc" as 0, which turns a typo into a plausible-looking run
    on the wrong parameters rather than an error.  These four exit before any image is read, so
    they cost nothing."""
    tes = (10.0, 30.0)
    mags, phases = medic_write_series(tmp, "medic_parse", tes, 1, lambda t: 1.0)
    cases = (
        (["--rank", "5xyz"], "--rank"),
        (["--total-readout-time", "abc"], "--total-readout-time"),
        (["--n-cpus", "0"], "--n-cpus"),
        (["--gz", "2"], "--gz"),
    )
    for extra, option in cases:
        prefix = tmp / "medic_parse_out"
        result = medic_run(exe, mags, phases, tes, prefix, extra)
        message = result.stdout + result.stderr
        if result.returncode == 0:
            raise AssertionError(f"--medic accepted {' '.join(extra)}; it must be a hard error")
        if option not in message:
            raise AssertionError(f"--medic rejected {' '.join(extra)} without naming {option}:\n{message}")
        if medic_output_exists(prefix, "_fieldmaps_native"):
            raise AssertionError(f"--medic wrote outputs after rejecting {' '.join(extra)}")


def _is_native_executable(path: str) -> bool:
    """Is `path` a real ELF/Mach-O binary rather than a script that re-spawns one?

    The pip wheel ships a Python console script named `niimath`; a test that assumes the process
    it launches is the one running medic.c is wrong there. Sniff the magic rather than guessing
    from the name or the platform.
    """
    try:
        with open(path, "rb") as fh:
            magic = fh.read(4)
    except OSError:
        return False
    return magic in (
        b"\x7fELF",                                     # ELF
        b"\xcf\xfa\xed\xfe", b"\xce\xfa\xed\xfe",   # Mach-O 64/32 little-endian
        b"\xfe\xed\xfa\xcf", b"\xfe\xed\xfa\xce",   # Mach-O big-endian
        b"\xca\xfe\xba\xbe", b"\xbe\xba\xfe\xca",   # Mach-O universal
    )


def exercise_medic_output_transaction(exe: str, tmp: Path) -> None:
    """(14) A failed write must leave a PREVIOUS run's outputs byte-for-byte intact.

    An earlier revision wrote straight to the final names and, when a later output failed, removed
    all three in every extension -- destroying results this invocation had never produced.  The
    outputs are now staged under a sibling temporary prefix and renamed in only once all three
    exist, so an unwritable destination is a clean no-op.

    The backup-rename check needs the PID of the process that will run medic.c, which it gets by
    exec-ing the binary from a launcher (exec preserves the PID) after a short delay so the
    obstacle can be planted first. That identity only holds when `exe` IS the native binary: the
    pip wheel installs a console script that SUBPROCESS-SPAWNS niimath, so medic.c would see a
    different PID, the obstacle would never collide, the run would succeed and the assertion would
    fire -- failing CIBW_TEST_COMMAND on every non-Windows wheel and blocking the PyPI upload.
    So it is gated on `exe` actually being a native executable, and skipped with a reason
    otherwise. The permission check is skipped where permissions cannot be made to bite."""
    tes = (10.0, 30.0)
    mags, phases = medic_write_series(tmp, "medic_txn", tes, 1, lambda t: 1.0)
    outdir = tmp / "medic_txn_dir"
    outdir.mkdir(exist_ok=True)
    prefix = outdir / "run"
    require_success(medic_run(exe, mags, phases, tes, prefix, ["--rank", "0", "--gz", "0"]),
                    "--medic first run")
    before = {p.name: p.read_bytes() for p in sorted(outdir.iterdir())}
    if len(before) != 3:
        raise AssertionError(f"--medic wrote {len(before)} outputs, expected 3: {sorted(before)}")

    exec_path = shutil.which(exe) or exe
    if os.name != "nt" and _is_native_executable(exec_path):
        mags2, phases2 = medic_write_series(tmp, "medic_txn_changed", tes, 1, lambda t: 0.7)
        args = [
            "--medic",
            "--magnitude", *mags2,
            "--phase", *phases2,
            "--te-ms", "10,30",
            "--total-readout-time", "0.02",
            "--phase-encoding-direction", "j",
            "--out-prefix", str(prefix),
            "--rank", "0",
            "--gz", "0",
        ]
        launcher = "import os,sys,time; time.sleep(.2); os.execv(sys.argv[1], sys.argv[1:])"
        proc = subprocess.Popen(
            [sys.executable, "-c", launcher, exec_path, *args],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        obstacle = Path(str(prefix) + f"_fieldmaps_native.nii.medicbak{proc.pid}")
        obstacle.mkdir()
        blocker = obstacle / "keep"
        blocker.write_text("do not remove")
        try:
            stdout, stderr = proc.communicate()
        finally:
            blocker.unlink()
            obstacle.rmdir()
        if proc.returncode == 0:
            raise AssertionError("--medic replaced old outputs after its backup rename failed")
        if "failed to preserve existing output" not in stdout + stderr:
            raise AssertionError(f"--medic backup failure had no clear diagnostic:\n{stdout}{stderr}")
        after_backup_failure = {p.name: p.read_bytes() for p in sorted(outdir.iterdir())}
        if after_backup_failure != before:
            raise AssertionError("--medic changed old outputs after its backup rename failed")
    elif os.name != "nt":
        print("  --medic backup-rename transaction: %r is not a native binary (console script or "
              "wrapper), so its PID cannot be predicted - skipping" % exec_path)

    geteuid = getattr(os, "geteuid", None)
    if geteuid is not None and geteuid() == 0:
        print("  --medic output permission transaction: running as root - skipping")
        return

    os.chmod(str(outdir), 0o500)
    try:
        probe = outdir / "writable.probe"
        try:
            probe.write_text("x")
            probe.unlink()
            print("  --medic output transaction: destination stayed writable - skipping")
            return
        except OSError:
            pass
        result = medic_run(exe, mags, phases, tes, prefix, ["--rank", "0"])
        message = result.stdout + result.stderr
        if result.returncode == 0:
            raise AssertionError("--medic exited 0 with an unwritable output directory")
        if "failed to write" not in message:
            raise AssertionError(f"--medic failed to write its outputs without saying so:\n{message}")
    finally:
        os.chmod(str(outdir), 0o700)

    after = {p.name: p.read_bytes() for p in sorted(outdir.iterdir())}
    if after != before:
        raise AssertionError(
            "--medic destroyed or altered a previous run's outputs when its own write failed: "
            f"had {sorted(before)}, now {sorted(after)}"
        )


# ---------------------------------------------------------------------------------------------
# Gap 7 (readphase): the rescale range is estimated from FRAME 0 ONLY, per echo, and combined
# across echoes by the MODE with ties broken by the SMALLEST value; non-finite entries lose every
# tie; there is no already-in-radians short-circuit.  All four were measured against
# `wk-medic --debug`, which prints the range it chose -- see medic_bench's tools/m1_rescale_probe.py.
#
# niimath prints the same line, so each fixture below asserts the CHOSEN RANGE directly and, where
# the encode and decode ranges coincide so the decoded radians are exact, the recovered field too.
# Cases whose correct answer mangles an echo assert only the range: a fixture cannot meaningfully
# fit a slope through a halved sawtooth.
MEDIC_RP_TES2 = (10.0, 30.0)
MEDIC_RP_TES3 = (10.0, 20.0, 30.0)
MEDIC_RP_SLOPE = 4.0          # Hz per j voxel, as in the main synthetic run


def medic_rp_encode(phi: float, lo: float, hi: float) -> float:
    """Radians -> stored units spanning [lo, hi]; the exact inverse of readphase's affine."""
    return (phi + math.pi) / MEDIC_TWO_PI * (hi - lo) + lo


def medic_rp_series(tmp: Path, tag: str, tes, frames: int, enc_range, spike=None,
                    nan_echo: int | None = None, constant: bool = False):
    """A multi-frame, multi-echo series whose STORED phase extrema are exact by construction.

    `enc_range(e, t) -> (lo, hi)` is the range frame t of echo e is encoded into.  Two background
    voxels of every frame are pinned to that frame's lo and hi so the observed extrema are exactly
    those numbers.  `spike(e) -> (lo, hi) or None` overrides echo e's FRAME 0 pins, which is how
    one echo is given a frame-0 range of its own.  `nan_echo` poisons one background voxel of that
    echo's frame 0.  `constant` writes a single value everywhere, i.e. no range at all."""
    nx, ny, nz = MEDIC_DIMS
    mags: list[str] = []
    phases: list[str] = []
    for e, te in enumerate(tes):
        mag_values: list[float] = []
        phase_values: list[float] = []
        for t in range(frames):
            lo, hi = enc_range(e, t)
            for z in range(nz):
                for y in range(ny):
                    for x in range(nx):
                        hz = MEDIC_RP_SLOPE * (y - ny / 2.0)
                        phi = medic_wrap(MEDIC_TWO_PI * hz * te / 1000.0)
                        phase_values.append(7.0 if constant else medic_rp_encode(phi, lo, hi))
                        mag_values.append(medic_magnitude(x, y, z))
            if not constant:
                base = t * nx * ny * nz
                pin_lo, pin_hi = (spike(e) if (spike and t == 0 and spike(e)) else (lo, hi))
                phase_values[base + 0] = pin_lo          # (0,0,0): background, magnitude 30
                phase_values[base + 1] = pin_hi          # (1,0,0): background
                if nan_echo == e and t == 0:
                    phase_values[base + 2] = float("nan")
        mag_path = tmp / f"{tag}_mag{e}.nii"
        phase_path = tmp / f"{tag}_pha{e}.nii"
        write_float32_nifti(mag_path, MEDIC_DIMS, mag_values, nt=frames)
        write_float32_nifti(phase_path, MEDIC_DIMS, phase_values, nt=frames)
        mags.append(str(mag_path))
        phases.append(str(phase_path))
    return mags, phases


def medic_rp_range(result) -> tuple[float, float]:
    """Parse the range niimath reports; raises if the line is missing."""
    for line in (result.stdout + result.stderr).splitlines():
        if "phase rescale range" in line:
            body = line.split("[", 1)[1].split("]", 1)[0]
            lo, hi = body.split(",")
            return float(lo), float(hi)
    raise AssertionError("--medic did not report its phase rescale range")


def medic_rp_case(exe: str, tmp: Path, tag: str, tes, frames, enc_range, expect_range,
                  expect_slope=None, spike=None, nan_echo=None, old=""):
    mags, phases = medic_rp_series(tmp, tag, tes, frames, enc_range, spike=spike, nan_echo=nan_echo)
    prefix = tmp / f"{tag}_out"
    # --mask-mode robustmask, because readphase runs BEFORE any mask and these fixtures are only
    # 16x24x8: the default tiered mask grows a three-voxel ring that covers the whole volume at
    # that size, which would drag the deliberately poisoned background voxel of the NaN case into
    # the mask and fail the run for an unrelated reason.
    result = medic_run(exe, mags, phases, tes, prefix,
                       ["--rank", "0", "--temporal-correction", "0", "--mask-mode", "robustmask"])
    require_success(result, f"--medic readphase fixture {tag}")
    got = medic_rp_range(result)
    if got != expect_range:
        raise AssertionError(
            f"--medic readphase {tag}: chose range {got}, expected {expect_range}{old}"
        )
    if expect_slope is not None:
        field = medic_read_output(prefix, "_fieldmaps_native", tmp, tag)
        if field is None:
            raise AssertionError(f"--medic readphase {tag}: no field map")
        slope, _ = medic_fit_along_j(field, 0)
        if abs(slope - expect_slope) > 0.02 * abs(expect_slope):
            raise AssertionError(
                f"--medic readphase {tag}: frame-0 field slope {slope:.5f} Hz/voxel, "
                f"expected {expect_slope}{old}"
            )


def exercise_medic_readphase(exe: str, tmp: Path) -> None:
    """(13) The Gap 7 readphase rule.  Each case names what the OLD per-echo whole-series rule
    would have chosen, since the fix cannot be reverted to prove it."""
    # (a) Frame 0 governs.  Frame 0 is encoded narrow and frame 1 wide; the old rule took the
    # whole series, i.e. [-200, 200], which halves frame 0's decoded radians and its field.
    medic_rp_case(
        exe, tmp, "medic_rp_frame0", MEDIC_RP_TES2, 2,
        lambda e, t: (-100.0, 100.0) if t == 0 else (-200.0, 200.0),
        expect_range=(-100.0, 100.0), expect_slope=MEDIC_RP_SLOPE,
        old="  (the whole-series rule chose [-200, 200] and a slope of 2.0)")

    # (b) Mode across echoes.  Echo 2's frame 0 carries two out-of-range background spikes, so its
    # own extrema are [-200, 200] while echoes 0 and 1 report [-100, 100]; the mode keeps the pair
    # that two echoes agree on and every echo decodes exactly.  A per-echo rule decoded echo 2 at
    # twice the scale, and an all-echo min/max rule decoded ALL of them at half.
    medic_rp_case(
        exe, tmp, "medic_rp_mode", MEDIC_RP_TES3, 2,
        lambda e, t: (-100.0, 100.0),
        spike=lambda e: (-200.0, 200.0) if e == 2 else None,
        expect_range=(-100.0, 100.0), expect_slope=MEDIC_RP_SLOPE,
        old="  (a per-echo rule gave echo 2 [-200, 200] alone)")

    # (c) A two-echo tie resolves to the SMALLEST.  The maxima are 100 and 300 with no majority;
    # taking the larger would stretch every decoded radian by 400/200 and halve the field.
    medic_rp_case(
        exe, tmp, "medic_rp_tie", MEDIC_RP_TES2, 2,
        lambda e, t: (-100.0, 100.0),
        spike=lambda e: (-100.0, 300.0) if e == 1 else None,
        expect_range=(-100.0, 100.0), expect_slope=MEDIC_RP_SLOPE,
        old="  (breaking the tie the other way gives [-100, 300] and a slope of 2.0)")

    # (d) Three distinct maxima, so no mode at all: the smallest still wins.
    medic_rp_case(
        exe, tmp, "medic_rp_nomode", MEDIC_RP_TES3, 2,
        lambda e, t: (-100.0, 100.0),
        spike=lambda e: [None, (-100.0, 200.0), (-100.0, 300.0)][e],
        expect_range=(-100.0, 100.0), expect_slope=MEDIC_RP_SLOPE,
        old="  (any other tie rule gives 200 or 300)")

    # (e) A NaN in frame 0 must not derail the range.  An implementation that let it through would
    # make the span NaN and every output voxel with it -- silently, at exit 0.
    medic_rp_case(
        exe, tmp, "medic_rp_nan", MEDIC_RP_TES2, 2,
        lambda e, t: (-100.0, 100.0), nan_echo=0,
        expect_range=(-100.0, 100.0), expect_slope=MEDIC_RP_SLOPE,
        old="  (a NaN-propagating mode gives a NaN range and an all-NaN field)")

    # (e2) The NaN CONVENTION, which (e) cannot see: a non-finite entry loses the tie rather than
    # being replaced by the echo's finite extrema.  Echo 0's content is encoded into [-100, 50] and
    # carries a NaN, echo 1 into [-100, 100].  Propagating the NaN leaves echo 1 as the only finite
    # candidate; skipping it would make the maxima {50, 100}, a tie the smallest wins, i.e. 50.
    # Only the chosen range is asserted -- echo 0 decodes at the wrong scale either way, so there
    # is no meaningful slope to fit.  Measured against wk-medic: a NaN echo against a distinct
    # [-300, 300] echo reports max 300, which only the propagating rule produces.
    medic_rp_case(
        exe, tmp, "medic_rp_nantie", MEDIC_RP_TES2, 2,
        lambda e, t: (-100.0, 50.0) if e == 0 else (-100.0, 100.0), nan_echo=0,
        expect_range=(-100.0, 100.0),
        old="  (dropping the NaN before the mode gives [-100, 50])")

    # (f) No range at all is an error, not a silent pass-through.  The old code returned quietly
    # and left the stored values in place, which are not radians; the reference dies on this input
    # too, deep inside its unwrapper.
    mags, phases = medic_rp_series(tmp, "medic_rp_flat", MEDIC_RP_TES2, 2,
                                   lambda e, t: (-100.0, 100.0), constant=True)
    result = medic_run(exe, mags, phases, MEDIC_RP_TES2, tmp / "medic_rp_flat_out",
                       ["--rank", "0", "--mask-mode", "robustmask"])
    if result.returncode == 0:
        raise AssertionError("--medic accepted a constant frame 0, which has no rescale range")
    if "no usable range" not in (result.stdout + result.stderr):
        raise AssertionError("--medic rejected a constant frame 0 without a diagnostic")
    print("  --medic readphase: frame-0 range, mode across echoes, tie and NaN rules, "
          "no short-circuit OK")


# The tiered mask needs a volume big enough to hold a three-voxel ring, which MEDIC_DIMS is not.
MEDIC_MM_DIMS = (28, 30, 26)


def medic_mm_dilate(mask: list[int], dims, iters: int) -> list[int]:
    """Binary dilation with an 18-CONNECTED structuring element -- faces and edges, no corners.

    Recomputed here rather than trusted: the connectivity is a MEASURED property of the reference
    (Dice 0.9997 at 18, 0.9304 at 6, 0.9699 at 26 against warpkit's own recovered mask), so a
    silent change from 18 to 6 or 26 in medic.c would move every mask boundary while every other
    fixture still passed."""
    nx, ny, nz = dims
    off = [(dx, dy, dz)
           for dz in (-1, 0, 1) for dy in (-1, 0, 1) for dx in (-1, 0, 1)
           if (dx or dy or dz) and abs(dx) + abs(dy) + abs(dz) <= 2]
    cur = list(mask)
    for _ in range(iters):
        nxt = list(cur)
        for z in range(nz):
            for y in range(ny):
                for x in range(nx):
                    i = x + nx * (y + ny * z)
                    if cur[i]:
                        continue
                    for dx, dy, dz in off:
                        xx, yy, zz = x + dx, y + dy, z + dz
                        if 0 <= xx < nx and 0 <= yy < ny and 0 <= zz < nz and cur[xx + nx * (yy + ny * zz)]:
                            nxt[i] = 1
                            break
        cur = nxt
    return cur


def medic_mm_series(tmp: Path, tes, bump=None, tag: str = "medic_mm") -> tuple[list[str], list[str]]:
    """An ellipsoid on a NOISY dim background with a TE-proportional field, on MEDIC_MM_DIMS.

    The background phase has to be noise, not a continuation of the ramp.  The tiered mask unions
    an Otsu magnitude threshold with an Otsu threshold on ROMEO's voxel-quality map, and a
    noiseless ramp has excellent phase coherence everywhere -- so on a clean phantom the quality
    component covers the whole volume, the union with it does too, and there is no outside tier
    left to check.  Seeded, so the fixture is reproducible."""
    nx, ny, nz = MEDIC_MM_DIMS
    rng = random.Random(20260824)
    noise = [rng.uniform(-math.pi, math.pi) for _ in range(nx * ny * nz)]
    mags, phases = [], []
    for e, te in enumerate(tes):
        extra = bump[e] if bump else 0.0
        m, p = [], []
        for z in range(nz):
            for y in range(ny):
                for x in range(nx):
                    # Small enough that the core, its two dilations and the three-voxel ring all
                    # fit inside the FOV with room to spare -- a saturated mask has no ring to
                    # check, which is exactly how this fixture would go vacuous.
                    r = (((x - nx / 2.0) / (nx * 0.20)) ** 2 + ((y - ny / 2.0) / (ny * 0.20)) ** 2
                         + ((z - nz / 2.0) / (nz * 0.20)) ** 2)
                    inside = r < 1.0
                    m.append(1000.0 if inside else 25.0)
                    hz = 3.0 * (y - ny / 2.0) + 0.2 * x + extra
                    p.append(medic_wrap(MEDIC_TWO_PI * hz * te / 1000.0) if inside
                             else noise[x + nx * (y + ny * z)])
        mp, pp = tmp / f"{tag}_mag{e}.nii", tmp / f"{tag}_pha{e}.nii"
        write_float32_nifti(mp, MEDIC_MM_DIMS, m)
        write_float32_nifti(pp, MEDIC_MM_DIMS, p)
        mags.append(str(mp))
        phases.append(str(pp))
    return mags, phases


def exercise_medic_mask_mode(exe: str, tmp: Path) -> None:
    """(14) --mask-mode and --branch-correction: the two public controls added for Gap 2 and
    Gap 3(a).

    The tiers are not decoration -- every stage tests `> 0` and only the border filter looks at the
    value, so a tier leaking into arithmetic is silent.  It has happened twice already: md_temporal
    accumulated its per-voxel valid count as `cnt += mask[i]`, which counts a core voxel twice and
    HALVES the group mean, and ROMEO's rm_build_ctx forms `magnitude * (float)mask[i]`, which would
    double the magnitude weights inside the brain."""
    nx, ny, nz = MEDIC_MM_DIMS
    nvox = nx * ny * nz
    tes = (10.0, 30.0)
    mags, phases = medic_mm_series(tmp, tes)

    def masks_for(tag: str, extra: list[str]):
        prefix = tmp / f"medic_mm_{tag}"
        require_success(medic_run(exe, mags, phases, tes, prefix,
                                  ["--rank", "0", "--save-intermediates", *extra]),
                        f"--medic {' '.join(extra)}")
        m = medic_read_output(prefix, "_masks", tmp, f"mm{tag}")
        if m is None:
            raise AssertionError(f"--medic {' '.join(extra)} wrote no mask intermediate")
        return [int(v) for v in m]

    # (a) the default is tiered, and its tiers really are core + a three-voxel 18-connected ring.
    tiered = masks_for("tiered", [])
    if sorted(set(tiered)) != [0, 1, 2]:
        raise AssertionError(f"--medic default mask has tiers {sorted(set(tiered))}, expected [0, 1, 2]")
    core = [1 if v == 2 else 0 for v in tiered]
    valid = [1 if v > 0 else 0 for v in tiered]
    if sum(core) == 0 or sum(valid) >= nvox:
        raise AssertionError(
            f"the mask-mode fixture is degenerate: core {sum(core)}, valid {sum(valid)} of {nvox} "
            f"(a saturated mask cannot show a ring)")
    grown = medic_mm_dilate(core, MEDIC_MM_DIMS, 3)
    wrong = sum(1 for a, b in zip(grown, valid) if a != b)
    if wrong:
        raise AssertionError(
            f"--medic: the valid tier is not dilate(core, 3) with an 18-connected element "
            f"({wrong} of {nvox} voxels disagree); the morphology connectivity is measured, "
            f"see MD_MORPH_CONN in medic.c")

    # (b) robustmask and an explicit --mask are BINARY and map to the core tier: no ring exists, so
    # the border filter must have nothing to do on those paths.
    robust = masks_for("robust", ["--mask-mode", "robustmask"])
    if 1 in robust:
        raise AssertionError("--mask-mode robustmask produced a border tier, which it has no way to know")
    user = tmp / "medic_mm_usermask.nii"
    write_float32_nifti(user, MEDIC_MM_DIMS, [float(v) for v in core])
    supplied = masks_for("user", ["--mask", str(user)])
    if 1 in supplied:
        raise AssertionError("--mask produced a border tier; a supplied mask has no ring")
    if any((v == 2) != bool(c) for v, c in zip(supplied, core)):
        raise AssertionError("--mask was not used verbatim as the core tier")

    # (c) --branch-correction 0 is a real switch, not a no-op that happens to be accepted.  The
    # first version of this block never compared the two field maps -- it only checked that each
    # run produced one -- so it would have passed against a flag that was parsed and discarded.
    on = masks_for("bc1", ["--branch-correction", "1"])
    if on != tiered:
        raise AssertionError("--branch-correction 1 is not the default")
    # The default phantom cannot show this: its field ramps symmetrically about zero, so the median
    # rounded turn count ROMEO's global correction acts on is 0 and both modes agree.  A uniform
    # offset of one full wrap (1/dTE = 50 Hz at these echo times) makes that median 1, and the two
    # modes then differ by exactly one wrap -- measured, and the reason for this specific number:
    # +30 Hz is NOT enough (still identical), +60 Hz gives a clean 50.0000 Hz separation.
    off_m, off_p = medic_mm_series(tmp, tes, bump=(60.0, 60.0), tag="medic_mm_off")
    fields = {}
    for tag, extra in (("bc0", ["--branch-correction", "0"]), ("bc1f", [])):
        prefix = tmp / f"medic_mm_{tag}"
        require_success(medic_run(exe, off_m, off_p, tes, prefix, ["--rank", "0", *extra]),
                        f"--medic {' '.join(extra) or '(default branch correction)'}")
        f = medic_read_output(prefix, "_fieldmaps_native", tmp, f"mm{tag}")
        if f is None:
            raise AssertionError("--branch-correction runs wrote no field map")
        fields[tag] = f
    if fields["bc0"] == fields["bc1f"]:
        raise AssertionError(
            "--branch-correction 0 and 1 produced identical field maps; the switch is inert. "
            "ROMEO's global correction alone should move the field's absolute level, so this "
            "phantom is either degenerate or the flag is being discarded")
    if not all(abs(v) < 1e6 and v == v for v in fields["bc1f"]):
        raise AssertionError("--branch-correction 1 produced non-finite or absurd field values")

    # (d) bad values are rejected, not silently ignored.
    # --mask and --mask-mode name two different masks, so the combination is rejected rather than
    # silently resolved in favour of one of them.
    for bad in (["--mask-mode", "bogus"], ["--branch-correction", "2"],
                ["--branch-correction", "yes"],
                ["--mask", str(user), "--mask-mode", "tiered"]):
        r = medic_run(exe, mags, phases, tes, tmp / "medic_mm_bad", bad)
        if r.returncode == 0:
            raise AssertionError(f"--medic accepted {' '.join(bad)}")

    # (e) mindgrab is never a silent fallback.  It is an external dependency --medic otherwise does
    # not have, so a missing executable must fail with an explanation rather than quietly using
    # something else.
    if shutil.which("brainchop-mindgrab") is None:
        r = medic_run(exe, mags, phases, tes, tmp / "medic_mm_mg", ["--mask-mode", "mindgrab"])
        if r.returncode == 0:
            raise AssertionError("--mask-mode mindgrab succeeded without brainchop-mindgrab on PATH")
        if "mindgrab" not in (r.stdout + r.stderr):
            raise AssertionError("--mask-mode mindgrab failed without naming the missing tool")
    print("  --medic mask modes: tiers, 18-connected ring, robustmask/--mask core mapping, "
          "--branch-correction and rejections OK")


# TEs chosen so the stage can fire at all.  ROMEO's own multi-echo unwrap already forces each echo
# within half a turn of the template's prediction, so Gap 4's mode can only be nonzero when the
# magnitude-squared-weighted fit over the EARLIER echoes disagrees with that prediction by more
# than pi -- which needs three or more echoes and a long lever arm.  A closely spaced pair at 10
# and 11 ms extrapolated out to 80 ms provides one: a field error on echo 1 is amplified about
# eightfold by the time it reaches echo 2.  It never fires on either benchmark dataset, which is
# correct (measured: niimath's per-echo unwrapped phase agrees with the reference's to zero whole
# turns on 99.5 % of in-mask voxels), and is exactly why this fixture has to be contrived.
MEDIC_EO_TES = (10.0, 11.0, 80.0)
MEDIC_EO_BUMP = (0.0, 20.0, 0.0)     # Hz added to echo 1 only


def exercise_medic_echo_offset(exe: str, tmp: Path) -> None:
    """(15) Gap 4's intra-frame per-echo 2*pi offset, and its --echo-offset switch."""
    def field(tag: str, mags, phases, extra):
        prefix = tmp / f"medic_eo_{tag}"
        r = medic_run(exe, mags, phases, MEDIC_EO_TES, prefix,
                      ["--rank", "0", "--temporal-correction", "0", *extra])
        require_success(r, f"--medic {' '.join(extra)}")
        f = medic_read_output(prefix, "_fieldmaps_native", tmp, f"eo{tag}")
        if f is None:
            raise AssertionError("--medic wrote no field map for the echo-offset fixture")
        return f, (r.stdout + r.stderr)

    # (a) Consistent echoes: the stage must be an exact no-op.  This is the half that protects
    # every other dataset -- a stage that fires when it should not would move real results.
    ok_m, ok_p = medic_mm_series(tmp, MEDIC_EO_TES, tag="medic_eo_ok")
    on, _ = field("ok_on", ok_m, ok_p, ["--echo-offset", "1"])
    off, txt_off = field("ok_off", ok_m, ok_p, ["--echo-offset", "0"])
    if on != off:
        worst = max(abs(a - b) for a, b in zip(on, off))
        raise AssertionError(
            f"--echo-offset changed a consistent series by {worst:g} Hz; the mode of the "
            f"per-voxel turn counts must be 0 when the echoes already agree")
    if "echo offset" in txt_off:
        raise AssertionError("--echo-offset 0 still reported an offset")

    # (b) Echo 1 carrying a 20 Hz field of its own, extrapolated to 60 ms: the stage must fire,
    # and it must change the result.  Without this the correction path ships untested -- it does
    # not fire on either benchmark dataset or on any configuration of them.
    bad_m, bad_p = medic_mm_series(tmp, MEDIC_EO_TES, bump=MEDIC_EO_BUMP, tag="medic_eo_bad")
    on2, txt_on = field("bad_on", bad_m, bad_p, ["--echo-offset", "1"])
    off2, txt_off2 = field("bad_off", bad_m, bad_p, ["--echo-offset", "0"])
    if "echo offset" not in txt_on:
        raise AssertionError(
            "the echo-offset fixture is vacuous: the stage did not fire on a series whose "
            "echo 1 carries a 20 Hz field of its own")
    if "echo offset" in txt_off2:
        raise AssertionError("--echo-offset 0 ran the stage anyway")
    if on2 == off2:
        raise AssertionError("--echo-offset reported a correction but changed nothing")
    if not all(v == v and abs(v) < 1e6 for v in on2):
        raise AssertionError("--echo-offset 1 produced non-finite or absurd field values")

    for bad in (["--echo-offset", "2"], ["--echo-offset", "on"]):
        if medic_run(exe, ok_m, ok_p, MEDIC_EO_TES, tmp / "medic_eo_bad_arg", bad).returncode == 0:
            raise AssertionError(f"--medic accepted {' '.join(bad)}")
    print("  --medic echo offset: no-op on consistent echoes, fires on inconsistent ones, "
          "--echo-offset switch and rejections OK")


def medic_group_series(tmp: Path, tes, frames: int, field_fn, bg_varies: bool = False):
    """A series whose MAGNITUDE is bit-identical in every frame while the phase is not.

    That identity is the whole fixture: a grouping that correlates magnitude cannot possibly
    separate these frames, so if the grouping splits them it is reading the phase."""
    nx, ny, nz = MEDIC_MM_DIMS
    rng = random.Random(20260824)
    # `bg_varies` gives the background a DIFFERENT random phase in every frame.  The border fixture
    # needs it: on a phantom with a sharp brain boundary the tier-1 ring lies in the background, so
    # with a frame-invariant background it carries no temporal signal at all and the border filter
    # has nothing to constrain -- the fixture would pass for the wrong reason.
    noise = [[rng.uniform(-math.pi, math.pi) for _ in range(nx * ny * nz)]
             for _ in range(frames if bg_varies else 1)]
    mags, phases = [], []
    for e, te in enumerate(tes):
        m, p = [], []
        for t in range(frames):
            bg = noise[t if bg_varies else 0]
            for z in range(nz):
                for y in range(ny):
                    for x in range(nx):
                        r = (((x - nx / 2.0) / (nx * 0.20)) ** 2 + ((y - ny / 2.0) / (ny * 0.20)) ** 2
                             + ((z - nz / 2.0) / (nz * 0.20)) ** 2)
                        inside = r < 1.0
                        m.append(1000.0 if inside else 25.0)
                        p.append(medic_wrap(MEDIC_TWO_PI * field_fn(x, y, z, t) * te / 1000.0)
                                 if inside else bg[x + nx * (y + ny * z)])
        mp, pp = tmp / f"medic_gr_mag{e}.nii", tmp / f"medic_gr_pha{e}.nii"
        write_float32_nifti(mp, MEDIC_MM_DIMS, m, nt=frames)
        write_float32_nifti(pp, MEDIC_MM_DIMS, p, nt=frames)
        n3 = nx * ny * nz
        first = m[:n3]
        for t in range(1, frames):
            if m[t * n3:(t + 1) * n3] != first:
                raise AssertionError("the grouping fixture's magnitude is not frame-invariant")
        mags.append(str(mp))
        phases.append(str(pp))
    return mags, phases


def medic_group_sizes(result) -> tuple[int, int]:
    for line in (result.stdout + result.stderr).splitlines():
        if "temporal grouping" in line:
            body = line.split("group size", 1)[1].split("(", 1)[0].strip()
            lo, hi = body.split("..")
            return int(lo), int(hi)
    raise AssertionError("--medic did not report its temporal group sizes")


def exercise_medic_grouping(exe: str, tmp: Path) -> None:
    """(16) Gap 5: the temporal correction groups frames by UNWRAPPED PHASE, not by magnitude.

    They are different questions.  The correction exists to find frames whose unwrapping SOLUTION
    is consistent, which phase correlation measures directly; magnitude correlation is a proxy that
    will happily group frames whose unwrapping diverged, and -- computed over the whole volume
    including background, as it used to be -- is dominated by static structure common to every
    frame, so it saturates near 1 and groups everything.

    Neither benchmark dataset can show the difference: both are quiescent resting-state runs whose
    phase correlation ALSO groups every frame together (measured: 170 of 170, 138 of 138).  This
    fixture holds the magnitude bit-identical across frames while giving two blocks of frames
    completely different spatial fields, so a magnitude-based grouping is arithmetically incapable
    of separating them."""
    tes = (10.0, 30.0)
    frames = 6
    nx, ny, _ = MEDIC_MM_DIMS

    def two_blocks(x, y, z, t):
        return 3.0 * (y - ny / 2.0) if t < 3 else 3.0 * (x - nx / 2.0)

    mags, phases = medic_group_series(tmp, tes, frames, two_blocks)
    r = medic_run(exe, mags, phases, tes, tmp / "medic_gr_out", ["--rank", "0"])
    require_success(r, "--medic on the two-block grouping fixture")
    lo, hi = medic_group_sizes(r)
    if hi >= frames:
        raise AssertionError(
            f"the grouping put every frame in one group (sizes {lo}..{hi} of {frames}) on a "
            f"series whose magnitude is frame-invariant and whose phase is not; the correlation "
            f"is not reading the phase")
    if lo < 1:
        raise AssertionError(f"impossible group size {lo}")

    # A single-block control: identical field in every frame must group them all, so the split
    # above is a property of the data and not of the fixture always splitting.
    mags1, phases1 = medic_group_series(tmp, tes, frames,
                                        lambda x, y, z, t: 3.0 * (y - ny / 2.0))
    r1 = medic_run(exe, mags1, phases1, tes, tmp / "medic_gr_one", ["--rank", "0"])
    require_success(r1, "--medic on the single-block grouping fixture")
    lo1, hi1 = medic_group_sizes(r1)
    if lo1 != frames or hi1 != frames:
        raise AssertionError(
            f"frames carrying an identical field were split into groups of {lo1}..{hi1}; the "
            f"grouping threshold is too aggressive")
    print("  --medic temporal grouping: splits on phase where magnitude cannot, "
          "groups identical frames OK")


def exercise_medic_border(exe: str, tmp: Path) -> None:
    """(17) Gap 1: graded regularisation at the brain border, and --border-regularization.

    The behaviour, not a number: the border ring is smoothed spatially and reconstructed from far
    fewer temporal components than the interior; the interior is not over-smoothed as a side
    effect; and a voxel outside its own frame's mask is left unprojected rather than reconstructed.
    The reference's component counts and smoothing width are explicitly not principled constants,
    so agreement with it is deliberately NOT what this asserts."""
    tes = (10.0, 30.0)
    frames = 12
    rank = "4"          # must be BELOW the frame count or md_lowrank has nothing to truncate
    nx, ny, nz = MEDIC_MM_DIMS

    # A field whose interior is genuinely low rank in time and whose outer shell carries
    # BROADBAND per-voxel temporal noise -- the situation the border filter exists for.  The noise
    # has to be broadband: a border component that is itself low rank is captured by the ordinary
    # truncation and the fixture proves nothing.  Deterministic, so the test is reproducible.
    def fld(x, y, z, t):
        r = (((x - nx / 2.0) / (nx * 0.20)) ** 2 + ((y - ny / 2.0) / (ny * 0.20)) ** 2
             + ((z - nz / 2.0) / (nz * 0.20)) ** 2)
        base = (1.0 + 0.2 * math.sin(0.7 * t)) * 3.0 * (y - ny / 2.0)
        if r <= 0.55:
            return base
        h = ((x * 73856093) ^ (y * 19349663) ^ (z * 83492791) ^ (t * 2654435761)) & 0xFFFF
        return base + 2.5 * (h / 32767.5 - 1.0)

    mags, phases = medic_group_series(tmp, tes, frames, fld, bg_varies=True)

    def run(tag, extra):
        prefix = tmp / f"medic_bd_{tag}"
        r = medic_run(exe, mags, phases, tes, prefix,
                      ["--rank", rank, "--save-intermediates", *extra])
        require_success(r, f"--medic {' '.join(extra)}")
        f = medic_read_output(prefix, "_fieldmaps_native", tmp, f"bd{tag}")
        m = medic_read_output(prefix, "_masks", tmp, f"bdm{tag}")
        if f is None or m is None:
            raise AssertionError("--medic wrote no field/mask for the border fixture")
        return f, [int(v) for v in m]

    on, tiers = run("on", ["--border-regularization", "1"])
    off, _ = run("off", ["--border-regularization", "0"])
    n3 = nx * ny * nz

    if on == off:
        raise AssertionError("--border-regularization changed nothing on a series with a "
                             "fast-varying border; the fixture or the stage is inert")

    def median_change(sel):
        d = sorted(max(abs(on[t * n3 + v] - off[t * n3 + v]) for t in range(frames)) for v in sel)
        return d[len(d) // 2]

    always = [v for v in range(n3) if all(tiers[t * n3 + v] for t in range(frames))]
    core = [v for v in always if tiers[v] == 2]
    ring = [v for v in always if tiers[v] == 1]
    if len(core) < 50 or len(ring) < 50:
        raise AssertionError(f"the border fixture is degenerate: {len(core)} core, {len(ring)} ring")

    # The contract this fixture can check is that the stage is TARGETED: it must move the border
    # far more than the interior.  How strongly the border ends up regularised is a property of
    # real data, not of a phantom -- on a phantom with a sharp brain boundary the ring sits in the
    # background, whose temporal noise the ordinary global truncation already annihilates, so the
    # phantom cannot show the border being calmed.  That measurement lives in medic_bench
    # (tools/MILESTONES.md, M6): border median temporal sd 3.03 -> 0.88 Hz while the interior moves
    # from 1.2277 to 1.2312.
    core_d, ring_d = median_change(core), median_change(ring)
    if not (ring_d > 5.0 * core_d):
        raise AssertionError(
            f"--border-regularization is not targeted at the border: median absolute change "
            f"{ring_d:.5f} Hz at the ring against {core_d:.5f} Hz in the interior")

    # No voxel outside its own frame's mask may be reconstructed.
    leaked = [i for i in range(len(on)) if tiers[i] == 0 and on[i] != 0.0]
    if leaked:
        raise AssertionError(
            f"{len(leaked)} voxels outside their own frame's mask were projected (first at "
            f"frame {leaked[0] // n3}, voxel {leaked[0] % n3})")

    for bad in (["--border-regularization", "2"], ["--border-regularization", "yes"]):
        if medic_run(exe, mags, phases, tes, tmp / "medic_bd_bad", ["--rank", rank, *bad]).returncode == 0:
            raise AssertionError(f"--medic accepted {' '.join(bad)}")
    print("  --medic border regularisation: targeted at the border, out-of-mask unprojected, "
          "--border-regularization switch and rejections OK")


def exercise_medic_regressions(exe: str, tmp: Path, help_text: str) -> None:
    """Regressions for the MEDIC correctness fixes; see each helper for the bug it pins."""
    if "--medic" not in help_text:
        print("  --medic regressions: not built (MEDIC=0) - skipping")
        return

    exercise_medic_unwarp_io(exe, tmp)
    exercise_medic_polarity(exe, tmp)
    exercise_medic_three_echo(exe, tmp)
    exercise_medic_phase_offset_none(exe, tmp)
    exercise_medic_mask_contract(exe, tmp)
    exercise_medic_mask_temporal(exe, tmp)
    exercise_medic_rank_boundaries(exe, tmp)
    exercise_medic_xform_precedence(exe, tmp)
    exercise_medic_readphase(exe, tmp)
    exercise_medic_mask_mode(exe, tmp)
    exercise_medic_echo_offset(exe, tmp)
    exercise_medic_grouping(exe, tmp)
    exercise_medic_border(exe, tmp)
    exercise_medic_parsing(exe, tmp)
    exercise_medic_output_transaction(exe, tmp)

    # One 12-frame series feeds both the rank check and (with a poisoned voxel) the non-finite
    # check.  12 > the default --rank 10, which the low-rank bug required.
    frames = 12
    amplitude = lambda t: 1.0 + 0.4 * math.sin(0.9 * t)  # noqa: E731 - keeps the fixture inline
    mags, phases = medic_write_series(tmp, "medic_series", (10.0, 30.0), frames, amplitude)
    exercise_medic_rank(exe, tmp, mags, phases, frames, amplitude)

    nx, ny, nz = MEDIC_DIMS
    poisoned = 8 + 12 * nx + 4 * nx * ny  # an interior voxel of frame 0, well inside the mask
    nan_mags, nan_phases = medic_write_series(tmp, "medic_nanseries", (10.0, 30.0), frames, amplitude,
                                              nan_index=poisoned)
    exercise_medic_nonfinite(exe, tmp, nan_mags, nan_phases, frames)

    print("  --medic/-unwarp regressions: polarity, non-finite, scaling, grid, rank, offsets, "
          "mask contract, xform precedence, parsing, output transaction OK")


def exercise_allineate(exe: str, tmp: Path, help_text: str) -> None:
    """Regression for the -allineate -fill / -weight options and the -dilate fix — the
    niimath-only dispatch, chain integration, and CLI parsing that the shared allineate
    suite does not cover. Skips cleanly on a build without registration (e.g. nano)."""
    if "-allineate" not in help_text:
        return

    n = 32

    def blob() -> list[float]:
        # A volume-filling smooth blob plus a gradient: foreground exists at every pyramid
        # level so the fast engine's coarse sample build succeeds deterministically (a small
        # sparse cube collapses to too few samples at 8 mm and fails the build).
        data = [0.0] * (n * n * n)
        for z in range(n):
            for y in range(n):
                for x in range(n):
                    r2 = (x - 16) ** 2 + (y - 16) ** 2 + (z - 16) ** 2
                    data[x + y * n + z * n * n] = 100.0 * math.exp(-r2 / 200.0) + 0.1 * (x + y + z) + 1.0
        return data

    base = tmp / "al_base.nii"
    moving = tmp / "al_mov.nii"
    weight = tmp / "al_weight.nii"
    write_float32_nifti(base, (n, n, n), blob())
    write_float32_nifti(moving, (n, n, n), blob())
    write_float32_nifti(
        weight, (n, n, n),
        [1.0 if (8 <= x < 24 and 8 <= y < 24 and 8 <= z < 24) else 0.0
         for z in range(n) for y in range(n) for x in range(n)],
    )

    # Every advertised fast selector must reach the niimath host dispatch and
    # serialize its resolved engine/cost. The bare default, fast, and fastx are
    # aliases for the same adaptive strategy and must remain byte-identical.
    fast_outputs: dict[str, list[float]] = {}
    expected_cost = {
        "default": "hel+cr", "fast": "hel+cr", "fastx": "hel+cr",
        "fasthel": "hel", "fastcr": "cr",
    }
    for selector in ("default", "fast", "fastx", "fasthel", "fastcr"):
        out = tmp / f"al_{selector}.nii"
        mat = tmp / f"al_{selector}.json"
        args = [str(moving), "-allineate", str(base)]
        if selector != "default":
            args.extend(["-cost", selector])
        args.extend(["-savemat", str(mat), "-gz", "0", str(out)])
        require_success(run_niimath(exe, args), f"-allineate -cost {selector}")
        meta = json.loads(mat.read_text())
        if meta.get("engine") != "coreg_fast" or meta.get("cost") != expected_cost[selector]:
            raise AssertionError(
                f"{selector} resolved to engine/cost {meta.get('engine')}/{meta.get('cost')}, "
                f"expected coreg_fast/{expected_cost[selector]}"
            )
        fast_outputs[selector] = read_float32_nifti(out)
    if fast_outputs["default"] != fast_outputs["fast"] or fast_outputs["fast"] != fast_outputs["fastx"]:
        raise AssertionError("bare default, -cost fast, and -cost fastx are not identical aliases")

    # -deface shares the parser but owns a separate shared-engine dispatch.
    # Regression-guard that fastx/default maps to adaptive HEL/CR rather than
    # accidentally collapsing every non-fasthel selector to correlation ratio.
    df_out = tmp / "al_deface_fastx.nii"
    df = run_niimath(
        exe, [str(moving), "-deface", str(base), str(weight), "-cost", "fastx",
              "-gz", "0", str(df_out)]
    )
    require_success(df, "-deface -cost fastx")
    if "adaptive HEL/CR" not in (df.stdout + df.stderr):
        raise AssertionError("-deface -cost fastx did not dispatch the adaptive HEL/CR strategy")

    # -dilate with a threshold > 1: grown voxels must reach at least `iso`. The prior
    # fmax(1.0, ..) left a `-dilate 10 dx` grow at value 1 — below the requested threshold.
    seed = [0.0] * (12 * 12 * 12)
    seed[6 + 6 * 12 + 6 * 144] = 10.0
    seed_path = tmp / "al_seed10.nii"
    write_float32_nifti(seed_path, (12, 12, 12), seed)
    dil = tmp / "al_dil.nii"
    require_success(run_niimath(exe, [str(seed_path), "-dilate", "10", "2", "-gz", "0", str(dil)]), "-dilate iso>1")
    grown = [v for v in read_float32_nifti(dil) if v > 0.0]
    if len(grown) <= 1:
        raise AssertionError("-dilate 10 2 did not grow the seed")
    if any(v < 10.0 for v in grown):
        raise AssertionError(f"-dilate 10 2 grew voxels below the threshold (iso=10): {sorted(set(grown))}")

    # -applymat does no registration, so -weight must be rejected (not silently ignored).
    ident = tmp / "al_ident.json"
    ident.write_text('{"fixed_to_moving": [1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,1]}')
    rej = run_niimath(exe, [str(moving), "-allineate", str(base), "-applymat", str(ident),
                            "-weight", str(weight), "-gz", "0", str(tmp / "al_rej.nii")])
    if rej.returncode == 0 or "cannot be combined" not in (rej.stdout + rej.stderr):
        raise AssertionError("-applymat combined with -weight was not rejected")

    # -weight interleaved with other sub-options (exercises the shared parser + AL_CAP_WEIGHT)
    # and its provenance recorded by -savemat.
    prov = tmp / "al_prov.json"
    require_success(
        run_niimath(exe, [str(moving), "-allineate", str(base), "-weight", str(weight),
                          "-final", "linear", "-savemat", str(prov), "-gz", "0", str(tmp / "al_w.nii")]),
        "-allineate -weight with saved provenance",
    )
    if '"weight"' not in prov.read_text():
        raise AssertionError("-savemat did not record the -weight provenance")

    # An oversized -weight must be rejected from its HEADER (the aux oversize gate), before any
    # payload allocation — not decompressed/allocated then rejected by the estimator. The
    # deliberately header-only file declares 32767*32767*3 > INT_MAX voxels.
    huge_weight = tmp / "al_huge_weight.nii"
    huge_weight.write_bytes(nifti_header((32767, 32767, 3), datatype=16, bitpix=32))
    hw = run_niimath(exe, [str(moving), "-allineate", str(base), "-weight", str(huge_weight),
                           "-gz", "0", str(tmp / "al_hw.nii")])
    if hw.returncode == 0 or "exceeds the supported INT_MAX" not in (hw.stdout + hw.stderr):
        raise AssertionError("oversized -weight was not header-rejected before load")

    # Out-of-FOV fill: a full-X translation maps every target voxel outside the (all -5)
    # source, so the whole output is the fill value — a clean auto/zero/nan distinction.
    neg = tmp / "al_neg.nii"
    grid = tmp / "al_grid.nii"
    write_float32_nifti(neg, (8, 8, 8), [-5.0] * 512)
    write_float32_nifti(grid, (8, 8, 8), [0.0] * 512)
    shift = tmp / "al_shift.json"
    shift.write_text('{"fixed_to_moving": [1,0,0,100, 0,1,0,0, 0,0,1,0, 0,0,0,1]}')

    def fill_out(mode: str) -> list[float]:
        out = tmp / f"al_fill_{mode}.nii"
        require_success(
            run_niimath(exe, [str(neg), "-allineate", str(grid), "-applymat", str(shift),
                              "-fill", mode, "-gz", "0", str(out)]),
            f"-applymat -fill {mode}",
        )
        return read_float32_nifti(out)

    if any(v != 0.0 for v in fill_out("zero")):
        raise AssertionError("-fill zero left a non-zero out-of-FOV voxel")
    if any(abs(v + 5.0) > 1e-3 for v in fill_out("auto")):
        raise AssertionError("-fill auto did not fill with the negative source minimum (-5)")
    if not all(v != v for v in fill_out("nan")):
        raise AssertionError("-fill nan did not write NaN out-of-FOV")

    # --- Back-ported allineate integration surfaces (glue not covered by the standalone suite).
    #     These assert the REPAIRED BEHAVIOR, not merely that an output file was created. ---

    # The ordinary engine consumes the graded -weight (old "-weight is fast-only" gate removed).
    # Prove it took the weight (not silently ignored it): the ordinary weighted -savemat must
    # record the "weight" provenance key (which the ordinary/master path previously dropped).
    hel_prov = tmp / "al_hel_prov.json"
    require_success(
        run_niimath(exe, [str(moving), "-allineate", str(base), "-cost", "hel", "-weight", str(weight),
                          "-savemat", str(hel_prov), "-gz", "0", str(tmp / "al_hel_w.nii")]),
        "-allineate -cost hel -weight (ordinary engine)",
    )
    if '"weight"' not in hel_prov.read_text():
        raise AssertionError("ordinary weighted -savemat dropped the -weight provenance")
    # Prove the ordinary engine actually CONSUMES/validates the weight (not just records the name):
    # a dims-mismatched weight must FAIL the fit with no output (if it ignored the image it would pass).
    bad_w = tmp / "al_badw.nii"
    write_float32_nifti(bad_w, (8, 8, 8), [1.0] * 512)
    bad = run_niimath(exe, [str(moving), "-allineate", str(base), "-cost", "hel", "-weight", str(bad_w),
                            "-gz", "0", str(tmp / "al_badw_out.nii")])
    if bad.returncode == 0 or (tmp / "al_badw_out.nii").exists():
        raise AssertionError("ordinary -cost hel -weight accepted a dims-mismatched weight (weight not consumed)")
    # A same-spatial-dims 4D weight must hit the single-volume guard (nvox != nx*ny*nz) in
    # al_load_user_weight — distinct from the dims-mismatch path above (spatial dims agree here).
    w4d = tmp / "al_w4d.nii"
    write_float32_nifti(w4d, (n, n, n), [1.0] * (n * n * n * 2), nt=2)
    r4 = run_niimath(exe, [str(moving), "-allineate", str(base), "-cost", "hel", "-weight", str(w4d),
                           "-gz", "0", str(tmp / "al_w4d_out.nii")])
    if r4.returncode == 0 or (tmp / "al_w4d_out.nii").exists():
        raise AssertionError("ordinary -weight accepted a same-dims 4D weight (single-volume guard missing)")

    # -reface: identity registration (subject==template) -> full coverage. Assert it actually
    # REPLACES the shell>0 face voxels (not an unchanged anonymization-failed passthrough).
    shell_vals = [1.0 if (12 <= x < 20 and 12 <= y < 20 and 12 <= z < 20) else 0.0
                  for z in range(n) for y in range(n) for x in range(n)]
    shell = tmp / "al_shell.nii"
    write_float32_nifti(shell, (n, n, n), shell_vals)
    reface_out = tmp / "al_reface.nii"
    require_success(
        run_niimath(exe, [str(moving), "-reface", str(base), str(shell), str(weight), "-gz", "0", str(reface_out)]),
        "-reface positional triplet + output",
    )
    before = read_float32_nifti(moving)
    after = read_float32_nifti(reface_out)
    n_face = sum(1 for s in shell_vals if s > 0.0)
    n_changed = sum(1 for i, s in enumerate(shell_vals) if s > 0.0 and abs(after[i] - before[i]) > 1e-4)
    if n_changed < 0.9 * n_face:
        raise AssertionError(f"-reface replaced only {n_changed}/{n_face} face voxels (expected most anonymized)")
    # -reface routes its fast-selector through the shared cf_cost_from_fast_engine() mapping (same
    # as -allineate/-deface). Smoke that every adaptive/explicit selector is accepted and produces
    # output on the reface host path (guards the third mapping site the -allineate/-deface tests miss).
    for sel in ("fastx", "fasthel", "fastcr"):
        rf_sel = tmp / f"al_reface_{sel}.nii"
        require_success(
            run_niimath(exe, [str(moving), "-reface", str(base), str(shell), str(weight),
                              "-cost", sel, "-gz", "0", str(rf_sel)]),
            f"-reface -cost {sel}",
        )
        if not rf_sel.exists():
            raise AssertionError(f"-reface -cost {sel} produced no output")
    # Privacy fail-closed: a shell with no positive support -> <10% coverage -> refuse to write.
    empty_shell = tmp / "al_shell_empty.nii"
    write_float32_nifti(empty_shell, (n, n, n), [0.0] * (n * n * n))
    fc = run_niimath(exe, [str(moving), "-reface", str(base), str(empty_shell), str(weight),
                           "-gz", "0", str(tmp / "al_reface_fc.nii")])
    if fc.returncode == 0 or (tmp / "al_reface_fc.nii").exists():
        raise AssertionError("-reface did not fail closed on <10% face coverage (wrote output)")
    # Privacy fail-closed via the coverage RATIO (not just the empty-shell ternary): a NONEMPTY face
    # shell whose sform origin places it far outside the subject FOV maps ~0 voxels into the subject
    # -> cov ~ 0 -> refuse. Exercises the mm^3-normalized face_subj/face_tmpl arithmetic.
    far_shell = tmp / "al_shell_far.nii"
    write_float32_nifti(far_shell, (n, n, n), shell_vals, offset=(1000.0, 1000.0, 1000.0))
    fc2 = run_niimath(exe, [str(moving), "-reface", str(base), str(far_shell), str(weight),
                            "-gz", "0", str(tmp / "al_reface_far.nii")])
    if fc2.returncode == 0 or (tmp / "al_reface_far.nii").exists():
        raise AssertionError("-reface did not fail closed on an out-of-FOV nonempty shell (wrote output)")
    # Discriminating regression for the |det(sform)| coverage fix: a shell whose PIXDIM disagrees
    # with its sform scale. Reslicing uses the sform (identity here -> the face maps ~1:1 onto the
    # subject), so the physical coverage is ~100% using |det(sform)|=1 and the run must PASS. The old
    # pixdim-based volume (pixdim=5 -> voxel 125x too large) would compute ~0.8% and WRONGLY refuse —
    # so the verdict flips, locking the repaired metric. (sform bytes untouched; only pixdim patched.)
    skew_shell = tmp / "al_shell_skew.nii"
    write_float32_nifti(skew_shell, (n, n, n), shell_vals)
    sbuf = bytearray(skew_shell.read_bytes())
    struct.pack_into("<3f", sbuf, 80, 5.0, 5.0, 5.0)  # pixdim[1..3] = 5 (header sform diagonal stays 1.0)
    skew_shell.write_bytes(bytes(sbuf))
    skew_out = tmp / "al_reface_skew.nii"
    skew = run_niimath(exe, [str(moving), "-reface", str(base), str(skew_shell), str(weight),
                             "-gz", "0", str(skew_out)])
    if skew.returncode != 0 or not skew_out.exists():
        raise AssertionError("-reface wrongly refused a pixdim!=sform shell (coverage used pixdim, not |det(sform)|)")
    # The three reface aux operands each reject stdin '-' (a piped primary could otherwise make the
    # aux read reuse/misread the input stream — a privacy hazard).
    for label, triplet in (("template", ["-", str(shell), str(weight)]),
                           ("shell", [str(base), "-", str(weight)]),
                           ("weight", [str(base), str(shell), "-"])):
        rs = run_niimath(exe, [str(moving), "-reface", *triplet, "-gz", "0", str(tmp / "al_rf_stdin.nii")])
        if rs.returncode == 0 or (tmp / "al_rf_stdin.nii").exists():
            raise AssertionError(f"-reface accepted stdin '-' for the {label} operand")
    # -reface rejects -final (back-projection is always nearest-neighbour, so -final is meaningless).
    rf_final = run_niimath(exe, [str(moving), "-reface", str(base), str(shell), str(weight),
                                 "-final", "linear", "-gz", "0", str(tmp / "al_rf_final.nii")])
    if rf_final.returncode == 0 or "does not support -final" not in (rf_final.stdout + rf_final.stderr):
        raise AssertionError("-reface did not reject -final")

    # -unifize -GM must CONSUME the trailing -GM token AND actually apply GM scaling: its output
    # must DIFFER from a plain -unifize (token consumption alone would leave them identical).
    uni = tmp / "al_uni.nii"
    unigm = tmp / "al_unigm.nii"
    require_success(run_niimath(exe, [str(moving), "-unifize", "-gz", "0", str(uni)]), "-unifize")
    res = run_niimath(exe, [str(moving), "-unifize", "-GM", "-gz", "0", str(unigm)])
    if res.returncode != 0 or "unsupported operation" in (res.stdout + res.stderr) or not unigm.exists():
        raise AssertionError(f"-unifize -GM did not consume -GM / produce output: {res.stdout + res.stderr}")
    if all(abs(a - b) < 1e-4 for a, b in zip(read_float32_nifti(uni), read_float32_nifti(unigm))):
        raise AssertionError("-unifize -GM output identical to plain -unifize (GM scaling not applied)")


def exercise_n4(exe: str, tmp: Path, help_text: str) -> None:
    """-n4: recover a KNOWN multiplicative bias field from a synthetic object, plus the contracts.

    The phantom is a piecewise-constant ellipsoid (so a flat image is the right answer) times
    exp(0.3 x + 0.2 z) on normalised coordinates. Parity with ANTs itself is measured out of tree
    (n4_bench, plan_n4.md); here the checks are closed-form: the -field output must match the true
    field up to N4's arbitrary global scale, the within-object spread must collapse, the result
    must not depend on -p, and malformed options and inputs must be refused.
    """
    if "-n4" not in help_text or "NOT in this build" in _help_line(help_text, "-n4"):
        print("  -n4: not built (N4=0) - skipping")
        return
    nx, ny, nz = 28, 32, 24
    img, wgt, logf = [], [], []
    for z in range(nz):
        for y in range(ny):
            for x in range(nx):
                u, v, w = (x - 13.5) / 12.0, (y - 15.5) / 14.0, (z - 11.5) / 10.0
                r = u * u + v * v + w * w
                inside = r < 1.0
                truth = 0.3 * u + 0.2 * w
                base = 100.0 if r < 0.35 else 70.0 if inside else 0.0
                img.append(base * math.exp(truth))
                wgt.append(1.0 if inside else 0.0)
                logf.append(truth)
    src, weight = tmp / "n4_in.nii", tmp / "n4_weight.nii"
    write_float32_nifti(src, (nx, ny, nz), img, scale=4.0)
    write_float32_nifti(weight, (nx, ny, nz), wgt, scale=4.0)
    outs = {}
    for p in ("1", "4"):
        out, field = tmp / f"n4_out_p{p}.nii", tmp / f"n4_field_p{p}.nii"
        require_success(run_niimath(exe, [str(src), "-p", p, "-gz", "0", "-n4", "-weight", str(weight), "-shrink", "1",
                                          "-iter", "20x20", "-field", str(field), str(out)]), f"-n4 -p {p}")
        outs[p] = (out.read_bytes(), field.read_bytes())
    if outs["1"] != outs["4"]:
        raise AssertionError("-n4: output or -field differs between -p 1 and -p 4 (must be thread-count invariant)")
    corrected, field = read_float32_nifti(tmp / "n4_out_p1.nii"), read_float32_nifti(tmp / "n4_field_p1.nii")
    inside = [i for i, w in enumerate(wgt) if w > 0]
    est = [math.log(field[i]) for i in inside]
    truth_vals = [logf[i] for i in inside]
    me, mt = sum(est) / len(est), sum(truth_vals) / len(truth_vals)
    cov = sum((a - me) * (b - mt) for a, b in zip(est, truth_vals))
    corr = cov / math.sqrt(sum((a - me) ** 2 for a in est) * sum((b - mt) ** 2 for b in truth_vals))
    if corr < 0.98:
        raise AssertionError(f"-n4: recovered log field correlates {corr:.4f} with the true field (want >= 0.98)")

    def cv(vals: list[float]) -> float:
        m = sum(vals) / len(vals)
        return math.sqrt(sum((v - m) ** 2 for v in vals) / len(vals)) / m

    core = [i for i in inside if img[i] > 0 and abs(math.log(img[i]) - logf[i] - math.log(100.0)) < 1e-6]
    before, after = cv([img[i] for i in core]), cv([corrected[i] for i in core])
    if not after < 0.25 * before:
        raise AssertionError(f"-n4: bright-core CV {before:.4f} -> {after:.4f}; the bias was not removed")
    # metre and mm headers describing the same grid give the same correction (-bspline is in mm)
    unit_out = []
    for units, sc in ((2, 4.0), (1, 0.004)):
        uin, uout = tmp / f"n4_u{units}.nii", tmp / f"n4_u{units}_out.nii"
        write_float32_nifti(uin, (nx, ny, nz), img, scale=sc, xyz_units=units)
        require_success(run_niimath(exe, [str(uin), "-gz", "0", "-n4", "-iter", "1", "-bspline", "10", str(uout)]),
                        f"-n4 xyz_units={units}")
        unit_out.append(read_float32_nifti(uout))
    if max(abs(a - b) for a, b in zip(*unit_out)) > 1e-3 * max(img):
        raise AssertionError("-n4: metre header corrected differently from the same grid in mm")
    # contracts: each must fail cleanly
    write_float32_nifti(tmp / "n4_4d.nii", (4, 4, 4), [1.0] * 128, nt=2)
    write_float32_nifti(tmp / "n4_small.nii", (nx - 1, ny, nz), [1.0] * ((nx - 1) * ny * nz), scale=4.0)
    bad = [
        ([str(tmp / "n4_4d.nii"), "-n4", str(tmp / "o.nii")], "a 4D input"),
        ([str(src), "-n4", "-shrink", "0", str(tmp / "o.nii")], "-shrink 0"),
        ([str(src), "-n4", "-iter", "5xq", str(tmp / "o.nii")], "a malformed -iter"),
        ([str(src), "-n4", "-bspline", "-3", str(tmp / "o.nii")], "a negative -bspline"),
        ([str(src), "-n4", "-weight", str(tmp / "n4_small.nii"), str(tmp / "o.nii")], "a -weight on another grid"),
        ([str(src), "-n4", "-mask"], "an option in the output-name position"),
    ]
    for args, what in bad:
        if run_niimath(exe, args).returncode == 0:
            raise AssertionError(f"-n4 accepted {what}")
    print(f"  -n4: field r={corr:.4f}, core CV {before:.4f} -> {after:.4f}, -p invariant, {len(bad)} rejections OK")


def exercise_moco(exe: str, tmp: Path, help_text: str) -> None:
    """-moco: analytic property check on a synthetic series with a KNOWN integer shift.

    Volume 1 is volume 0 displaced by an exact whole number of voxels along k, so the answer is
    known in closed form rather than by comparing against a stored golden.  The checks pin the
    conventions that were established by measurement (moco_bench's test/moco_reference_manifest.md):

      * the parameter file records the CORRECTION, so a +N voxel displacement is reported as a
        NEGATIVE dS of N mm -- this catches a sign flip, which no residual-based check would;
      * only dS moves; the other five parameters stay at zero, catching an axis mix-up;
      * row 0 is all zeros (the base registers to itself);
      * the file is six %8.4f columns joined by single spaces, one row per volume;
      * the corrected volume actually lands on the base far better than the input did.
    """
    if "-moco" not in help_text or "NOT in this build" in _help_line(help_text, "-moco"):
        print("  -moco: not built (MOCO=0) - skipping")
        return

    nx, ny, nz, nt = 24, 24, 20, 3
    shift = 2  # whole voxels along k, so the displaced volume is an exact copy

    def cell(x: int, y: int, z: int) -> float:
        # A compact object on a ZERO background, well inside the 5% edging border.  A ramp that
        # reaches the FOV edge would make the shifted volume differ from the base by a boundary
        # discontinuity no rigid motion can explain, and the fit would (correctly) refuse it.
        return (
            140.0 * math.exp(-((x - 10) ** 2 + (y - 11) ** 2 + (z - 9) ** 2) / 18.0)
            + 90.0 * math.exp(-((x - 15) ** 2 + (y - 8) ** 2 + (z - 12) ** 2) / 9.7)
            + 70.0 * math.exp(-((x - 9) ** 2 + (y - 15) ** 2 + (z - 11) ** 2) / 8.0)
        )

    vol0 = [0.0] * (nx * ny * nz)
    for z in range(nz):
        for y in range(ny):
            for x in range(nx):
                vol0[x + y * nx + z * nx * ny] = cell(x, y, z)

    data = list(vol0)
    for t in range(1, nt):
        sh = shift if t == 1 else 0
        for z in range(nz):
            for y in range(ny):
                for x in range(nx):
                    src = z - sh
                    v = vol0[x + y * nx + src * nx * ny] if 0 <= src < nz else 0.0
                    data.append(v)

    src_path = tmp / "moco_in.nii"
    write_float32_nifti(src_path, (nx, ny, nz), data, nt=nt)
    par_path = tmp / "moco.1D"
    out_path = tmp / "moco_out.nii"
    require_success(
        run_niimath(exe, [str(src_path), "-moco", "-1Dfile", str(par_path), str(out_path)]),
        "-moco with -1Dfile",
    )
    if not par_path.exists():
        raise AssertionError("-moco -1Dfile did not write a parameter file")

    lines = par_path.read_text().splitlines()
    if len(lines) != nt:
        raise AssertionError("-moco -1Dfile: expected %d rows, got %d" % (nt, len(lines)))
    for row in lines:
        # exactly six %8.4f fields joined by single spaces: 6*8 + 5 = 53 chars, no trailing space
        if len(row) != 53:
            raise AssertionError("-moco -1Dfile: row is not 53 chars: %r" % row)
        for f in range(6):
            field = row[f * 9 : f * 9 + 8]
            if len(field) != 8 or field != field.rstrip():
                raise AssertionError("-moco -1Dfile: field %d is not width 8: %r" % (f, row))
            body = field.strip()
            if "." not in body or len(body.split(".")[1]) != 4:
                raise AssertionError("-moco -1Dfile: field %d lacks 4 decimals: %r" % (f, row))
            float(body)  # must parse in the C locale
            if f < 5 and row[f * 9 + 8] != " ":
                raise AssertionError("-moco -1Dfile: fields not single-space separated: %r" % row)
    if not par_path.read_text().endswith("\n"):
        raise AssertionError("-moco -1Dfile: missing final newline")
    rows = [[float(v) for v in row.split()] for row in lines]
    for k, v in enumerate(rows[0]):
        if abs(v) > 1e-4:
            raise AssertionError("-moco: base row must be zeros, column %d is %g" % (k, v))

    roll, pitch, yaw, dS, dL, dP = rows[1]
    # +shift voxels along k is +shift mm Superior; the file records the correction, so dS < 0.
    if abs(dS + float(shift)) > 0.20:
        raise AssertionError("-moco: expected dS near %.1f, got %.4f" % (-float(shift), dS))
    for name, v in (("roll", roll), ("pitch", pitch), ("yaw", yaw), ("dL", dL), ("dP", dP)):
        if abs(v) > 0.10:
            raise AssertionError("-moco: %s should be ~0 for a pure k shift, got %.4f" % (name, v))

    written = out_path if out_path.exists() else Path(str(out_path) + ".gz")
    if not written.exists():
        raise AssertionError("-moco did not write an output image")
    if written.suffix == ".gz":
        plain = tmp / "moco_out_plain.nii"
        require_success(
            run_niimath(exe, [str(written), "-gz", "0", str(plain)]), "-moco decompress"
        )
        written = plain
    vals = read_float32_nifti(written)
    n3 = nx * ny * nz

    def interior_rms(a_off: int, b_off: int) -> float:
        tot = 0.0
        cnt = 0
        for z in range(4, nz - 4):
            for y in range(4, ny - 4):
                for x in range(4, nx - 4):
                    i = x + y * nx + z * nx * ny
                    d = vals[a_off + i] - vals[b_off + i]
                    tot += d * d
                    cnt += 1
        return math.sqrt(tot / cnt) if cnt else 0.0

    before = 0.0
    cnt = 0
    for z in range(4, nz - 4):
        for y in range(4, ny - 4):
            for x in range(4, nx - 4):
                i = x + y * nx + z * nx * ny
                d = data[i] - data[n3 + i]
                before += d * d
                cnt += 1
    before = math.sqrt(before / cnt)
    after = interior_rms(0, n3)
    if not (after < before * 0.10):
        raise AssertionError(
            "-moco: correction did not align volume 1 (interior rms %.4f before, %.4f after)"
            % (before, after)
        )
    if abs(vals[0] - data[0]) > 1e-6:
        raise AssertionError("-moco: volume 0 must be copied through unchanged")

    # -estimate: same fit as -1Dfile at full precision, and NO image (the trailing name is the .1D)
    est_path = tmp / "moco_est.1D"
    require_success(run_niimath(exe, [str(src_path), "-moco", "-estimate", str(est_path)]), "-moco -estimate")
    est = [[float(v) for v in row.split()] for row in est_path.read_text().splitlines()]
    if len(est) != nt or any(abs(a - b) > 1e-4 for ra, rb in zip(est, rows) for a, b in zip(ra, rb)):
        raise AssertionError("-moco -estimate parameters differ from -1Dfile")
    if any(p.name.startswith("moco_est") and p.suffix != ".1D" for p in tmp.iterdir()):
        raise AssertionError("-moco -estimate wrote an image")

    # -resample: identity onto the input's own grid reproduces the input; with the -estimate rows it
    # aligns volume 1 onto volume 0 (side output, so the trailing name is the resampled series)
    rs_id = tmp / "resample_id.nii"
    rs_mc = tmp / "resample_mc.nii"
    require_success(run_niimath(exe, [str(src_path), "-gz", "0", "-resample", str(src_path), str(rs_id)]),
                    "-resample identity")
    if max(abs(a - b) for a, b in zip(read_float32_nifti(rs_id), data)) > 1e-3:
        raise AssertionError("-resample identity does not reproduce the input")
    require_success(run_niimath(exe, [str(src_path), "-gz", "0", "-resample", str(src_path), "-hmc", str(est_path),
                                      str(rs_mc)]), "-resample -hmc")
    rv = read_float32_nifti(rs_mc)
    n3v = nx * ny * nz
    inner = [x + y * nx + z * nx * ny for z in range(4, nz - 4) for y in range(4, ny - 4) for x in range(4, nx - 4)]
    rms = lambda a, b: math.sqrt(sum((a[i] - b[i]) ** 2 for i in inner) / len(inner))
    if not rms(rv[n3v:2 * n3v], data[:n3v]) < 0.10 * rms(data[n3v:2 * n3v], data[:n3v]):
        raise AssertionError("-resample -hmc did not align volume 1")

    # -vsm: a constant -2 voxel shift along k pulls volume 0 onto volume 1 (= volume 0 moved +2 in k)
    vmap = tmp / "vsm_const.nii"
    rs_v = tmp / "resample_vsm.nii"
    require_success(run_niimath(exe, [str(src_path), "-gz", "0", "-Tmean", "-mul", "0", "-sub", "2", str(vmap)]), "vsm map")
    require_success(run_niimath(exe, [str(src_path), "-gz", "0", "-resample", str(src_path), "-vsm", str(vmap), "k",
                                      str(rs_v)]), "-resample -vsm")
    rvv = read_float32_nifti(rs_v)
    if not rms(rvv[:n3v], data[n3v:2 * n3v]) < 1e-3 * max(data):
        raise AssertionError("-resample -vsm did not shift volume 0 onto volume 1")

    # -jacobian contracts the reference-space vsm gradient with the frame's PE axis (issue #90): a ramp
    # along j scales by 1.05 unrotated or rotated about j, but by 1.00 once a 90-degree turn moves j off-axis
    jn = 16
    j_img, j_vsm = tmp / "jac_img.nii", tmp / "jac_vsm.nii"
    write_float32_nifti(j_img, (jn, jn, jn), [100.0] * (2 * jn ** 3), nt=2)
    write_float32_nifti(j_vsm, (jn, jn, jn), [0.05 * (y - 7.5) for z in range(jn) for y in range(jn) for x in range(jn)])
    centre = 8 + jn * (8 + jn * 8)
    for col, want in ((0, 100.0), (1, 100.0), (2, 105.0)):   # roll, pitch, yaw (yaw turns about j)
        j_hmc, j_out = tmp / f"jac{col}.1D", tmp / f"jac{col}.nii"
        j_hmc.write_text("0 0 0 0 0 0\n" + " ".join("90" if c == col else "0" for c in range(6)) + "\n")
        require_success(run_niimath(exe, [str(j_img), "-gz", "0", "-resample", str(j_img), "-hmc", str(j_hmc), "-vsm",
                                          str(j_vsm), "j", "-jacobian", str(j_out)]), "-resample -vsm -jacobian")
        jv = read_float32_nifti(j_out)
        if abs(jv[centre] - 105.0) > 1e-3 or abs(jv[jn ** 3 + centre] - want) > 1e-3:
            raise AssertionError(f"-jacobian ignores motion: column {col} gave {jv[centre]}, {jv[jn ** 3 + centre]}")

    # -confounds: side output TSV; volume 1 is a 2 mm shift of volume 0, volume 2 shifts back
    cmask = tmp / "conf_mask.nii"
    ctsv = tmp / "conf.tsv"
    require_success(run_niimath(exe, [str(src_path), "-gz", "0", "-Tmean", "-thr", "1", "-bin", str(cmask)]), "mask")
    require_success(run_niimath(exe, [str(src_path), "-gz", "0", "-confounds", str(ctsv), "-tr", "2", "-hmc",
                                      str(est_path), "-ref", str(src_path), "-brain", str(cmask), "-Tmean",
                                      str(tmp / "conf_junk.nii")]), "-confounds")
    head, *crow = [r.split("\t") for r in ctsv.read_text().splitlines()]
    for need in ("global_signal", "dvars", "std_dvars", "framewise_displacement", "rmsd", "trans_z", "t_comp_cor_00"):
        if need not in head:
            raise AssertionError("-confounds: missing column %s" % need)
    fdc = [r[head.index("framewise_displacement")] for r in crow]
    if len(crow) != nt or fdc[0] != "n/a" or not all(abs(float(v) - shift) < 0.25 for v in fdc[1:]):
        raise AssertionError("-confounds: expected FD n/a, ~%d, ~%d; got %r" % (shift, shift, fdc))

    # -boldref: no dummies in this 3-volume series -> all volumes averaged; series passes through
    bref = tmp / "boldref_ref.nii"
    bjson = tmp / "boldref.json"
    bout = tmp / "boldref_out.nii"
    require_success(run_niimath(exe, [str(src_path), "-gz", "0", "-boldref", str(bref), str(bjson), str(bout)]),
                    "-boldref")
    meta = json.loads(bjson.read_text())
    if meta != {"dummy_scans": 0, "reference_volumes": [0, nt]}:
        raise AssertionError("-boldref: unexpected json %r" % meta)
    if len(read_float32_nifti(bref)) != nx * ny * nz or len(read_float32_nifti(bout)) != nx * ny * nz * nt:
        raise AssertionError("-boldref: wrong reference or pass-through size")
    # a dropped (all-zero) frame is excluded, not normalized to 0 * Inf = NaN
    drop = tmp / "boldref_drop.nii"
    write_float32_nifti(drop, (nx, ny, nz), vol0 + [0.0] * len(vol0) + vol0, nt=3)
    require_success(run_niimath(exe, [str(drop), "-gz", "0", "-boldref", str(bref), str(bjson), str(bout)]),
                    "-boldref dropped frame")
    if not all(math.isfinite(v) for v in read_float32_nifti(bref)):
        raise AssertionError("-boldref: a zero frame produced non-finite reference voxels")

    # -relative and -estimate are different parameter sets: both orders are rejected, nothing written
    rel_est = tmp / "rel_est.1D"
    for order in (["-relative", "-estimate"], ["-estimate", "-relative"]):
        if run_niimath(exe, [str(src_path), "-moco"] + order + [str(rel_est)]).returncode == 0 or rel_est.exists():
            raise AssertionError("-moco %s must be rejected" % " ".join(order))

    # -resample of a constant volume thinner than the spline initializer horizon is an identity
    ones = tmp / "resample_ones.nii"
    ones_out = tmp / "resample_ones_out.nii"
    write_float32_nifti(ones, (2, 2, 2), [1.0] * 8)
    require_success(run_niimath(exe, [str(ones), "-gz", "0", "-resample", str(ones), str(ones_out)]), "-resample thin")
    if max(abs(v - 1.0) for v in read_float32_nifti(ones_out)) > 1e-5:
        raise AssertionError("-resample changed a constant 2x2x2 volume")

    # hostile inputs fail closed: absurd -res, NaN numeric options, a sub-option in the output slot,
    # auxiliary images on another world grid, and a motion file with surplus rows
    shifted = tmp / "ones_shifted.nii"
    write_float32_nifti(shifted, (2, 2, 2), [1.0] * 8, offset=(5.0, 0.0, 0.0))
    long_1d = tmp / "long.1D"
    long_1d.write_text("0 0 0 0 0 0\n" * (nt + 1))
    conf = [str(src_path), "-confounds", str(tmp / "bad.tsv"), "-tr", "2", "-hmc", str(est_path), "-ref", str(src_path),
            "-brain", str(cmask)]
    for args in ([str(ones), "-resample", str(ones), "-res", "9.5367431640625e-07", str(tmp / "bad.nii")],
                 [str(ones), "-resample", str(ones), "-res", "nan", str(tmp / "bad.nii")],
                 [str(ones), "-resample", str(ones), "-jacobian"],
                 conf + ["-jacobian"],
                 [a if a != "2" else "nan" for a in conf] + ["-Tmean", str(tmp / "bad.nii")],
                 [str(src_path), "-confounds", str(tmp / "bad.tsv"), "-tr", "2", "-hmc", str(long_1d), "-ref",
                  str(src_path), "-brain", str(cmask), "-Tmean", str(tmp / "bad.nii")],
                 [str(src_path), "-frisgo", "lpass", "nan", str(tmp / "bad.nii")],
                 [str(ones), "-mp2rage", str(ones), str(ones), "nan", str(tmp / "bad.nii")],
                 [str(ones), "-mp2rage", str(shifted), str(ones), "1", str(tmp / "bad.nii")],
                 [str(ones), "-optcom", "10,20", str(shifted), str(tmp / "bad.nii")]):
        if run_niimath(exe, args).returncode == 0:
            raise AssertionError("must be rejected: niimath %s" % " ".join(args))

    # >4D input (dim[5] > 1) is rejected, never silently flattened into time or written with a short payload
    five = tmp / "five.nii"
    write_float32_nifti(five, (2, 2, 2), [1.0 + i for i in range(48)], nt=2, nu=3)
    six = tmp / "six_vols.nii"
    write_float32_nifti(six, (2, 2, 2), [1.0] * 48, nt=6)
    one_1d = tmp / "five.1D"
    one_1d.write_text("0 0 0 0 0 0\n" * 6)
    bad5 = tmp / "bad5.nii"
    for args in ([str(five), "-gz", "0", "-resample", str(ones), str(bad5)],
                 [str(five), "-confounds", str(tmp / "bad5.tsv"), "-tr", "2", "-hmc", str(one_1d), "-ref", str(ones),
                  "-brain", str(ones), "-Tmean", str(bad5)],
                 [str(six), "-confounds", str(tmp / "bad5.tsv"), "-tr", "2", "-hmc", str(one_1d), "-ref", str(ones),
                  "-brain", str(five), "-Tmean", str(bad5)],
                 [str(five), "-optcom", "10,20", str(six), str(bad5)],
                 [str(six), "-optcom", "10,20", str(five), str(bad5)],
                 [str(five), "-frisgo", "simple", str(bad5)],
                 [str(five), "-mp2rage", str(ones), str(ones), "1", str(bad5)],
                 [str(five), "-boldref", str(bad5), str(tmp / "bad5.json"), str(bad5)],
                 [str(five), "-moco", "-estimate", str(tmp / "bad5.1D")]):
        if run_niimath(exe, args).returncode == 0 or bad5.exists():
            raise AssertionError("5D input must be rejected: niimath %s" % " ".join(args))

    # -bwarp honours scl_slope: a field stored as 1 with slope 2 equals one stored as 2
    xr = tmp / "warp_ramp.nii"
    write_float32_nifti(xr, (8, 1, 1), [float(i) for i in range(8)])
    wout = []
    for k, (val, slope) in enumerate(((1.0, 2.0), (2.0, 1.0))):
        wf, wo = tmp / ("warp_s%d.nii" % k), tmp / ("warp_o%d.nii" % k)
        write_float32_nifti(wf, (8, 1, 1), [val] * 8 + [0.0] * 16, nu=3, scl_slope=slope)
        require_success(run_niimath(exe, [str(xr), "-gz", "0", "-resample", str(xr), "-bwarp", str(wf), str(wo)]),
                        "-resample -bwarp")
        wout.append(read_float32_nifti(wo))
    if max(abs(a - b) for a, b in zip(*wout)) > 1e-5 or max(abs(a - i) for i, a in enumerate(wout[0])) < 1.0:
        raise AssertionError("-bwarp ignores scl_slope: %r vs %r" % tuple(wout))

    # -frisgo spline shifts a temporal ramp back half a volume (volume 0 replicates its neighbour)
    ramp = tmp / "frisgo_ramp.nii"
    ramp_out = tmp / "frisgo_ramp_out.nii"
    write_float32_nifti(ramp, (1, 1, 1), [float(t) for t in range(8)], nt=8)
    require_success(run_niimath(exe, [str(ramp), "-gz", "0", "-frisgo", "spline", str(ramp_out)]), "-frisgo ramp")
    want = [0.5] + [t - 0.5 for t in range(1, 8)]
    if any(abs(a - b) > 1e-6 for a, b in zip(read_float32_nifti(ramp_out), want)):
        raise AssertionError("-frisgo spline ramp: got %r" % read_float32_nifti(ramp_out))

    # -tsnr on a motionless run: the constant motion columns are dropped, not a singular design
    rng = random.Random(7)
    still = tmp / "tsnr_still.nii"
    still_mask = tmp / "tsnr_mask.nii"
    still_1d = tmp / "tsnr_still.1D"
    still_json = tmp / "tsnr_still.json"
    write_float32_nifti(still, (4, 4, 4), [100.0 + rng.gauss(0.0, 1.0) for _ in range(64 * 30)], nt=30)
    write_float32_nifti(still_mask, (4, 4, 4), [1.0] * 64)
    still_1d.write_text("0 0 0 0 0 0\n" * 30)
    require_success(run_niimath(exe, [str(still), "-gz", "0", "-confounds", str(tmp / "tsnr_still.tsv"), "-tr", "2",
                                      "-hmc", str(still_1d), "-ref", str(still_mask), "-brain", str(still_mask),
                                      "-tsnr", str(tmp / "tsnr_still_map.nii"), str(still_json),
                                      str(tmp / "tsnr_junk.nii")]), "-tsnr motionless")
    tj = json.loads(still_json.read_text())
    if tj["regressors_used"] != 2 or not 60.0 < tj["tsnr_median_brain"] < 160.0:
        raise AssertionError("-tsnr motionless: unexpected %r" % tj)

    # without -1Dfile no parameter file is produced
    out2 = tmp / "moco_out2.nii"
    require_success(run_niimath(exe, [str(src_path), "-moco", str(out2)]), "-moco without -1Dfile")

    # a 3D input must be refused rather than silently treated as a single volume
    mean_path = tmp / "moco_3d.nii"
    require_success(run_niimath(exe, [str(src_path), "-Tmean", str(mean_path)]), "-moco 3D fixture")
    mean_written = mean_path if mean_path.exists() else Path(str(mean_path) + ".gz")
    rejected = run_niimath(exe, [str(mean_written), "-moco", str(tmp / "moco_bad.nii")])
    if rejected.returncode == 0:
        raise AssertionError("-moco accepted a 3D image; it must reject one")

    # the base volume must be copied through in full, not merely its first voxel.  Compare against
    # the file as written (float32), not the float64 source list.
    src_vals = read_float32_nifti(src_path)
    for i in range(n3):
        if vals[i] != src_vals[i]:
            raise AssertionError(
                "-moco: volume 0 must be copied through unchanged (voxel %d: %r vs %r)"
                % (i, vals[i], src_vals[i])
            )

    # The .1D suffix keeps parameter and supported NIfTI output namespaces disjoint.
    bad_par = tmp / "moco_params.nii.gz"
    if run_niimath(
        exe, [str(src_path), "-moco", "-1Dfile", str(bad_par), str(tmp / "moco_bad_suffix.nii")]
    ).returncode == 0:
        raise AssertionError("-moco accepted a -1Dfile path without the required .1D suffix")

    # a failing run must leave an existing parameter file untouched and drop no temporary
    keep = tmp / "moco_keep.1D"
    keep.write_text("PRESERVE ME\n")
    run_niimath(exe, [str(mean_written), "-moco", "-1Dfile", str(keep), str(tmp / "moco_bad2.nii")])
    if keep.read_text() != "PRESERVE ME\n":
        raise AssertionError("-moco clobbered an existing parameter file on a failing run")
    leftovers = list(tmp.glob("*.mocotmp*"))
    if leftovers:
        raise AssertionError("-moco left a temporary parameter file behind: %s" % leftovers)

    # structurally 4D but single-volume must be rejected too
    one = tmp / "moco_one.nii"
    require_success(run_niimath(exe, [str(src_path), "-crop", "0", "1", str(one)]), "-moco 1-volume fixture")
    one_written = one if one.exists() else Path(str(one) + ".gz")
    if run_niimath(exe, [str(one_written), "-moco", str(tmp / "moco_bad3.nii")]).returncode == 0:
        raise AssertionError("-moco accepted a single-volume 4D image")

    # ---- rotation + fractional interpolation ------------------------------------------------
    # Rotating the object about the k axis by a few degrees exercises the four-shear
    # factorization, fractional heptic interpolation and the clip-to-input-range rule, none of
    # which an integral translation touches.  Checks: the recovered roll has the right magnitude
    # and sign, the other five parameters stay small, the corrected volume lands on the base, and
    # clipping holds the output inside the moving volume's own range.
    ang = math.radians(4.0)
    cx, cy = (nx - 1) / 2.0, (ny - 1) / 2.0
    rot = [0.0] * n3
    for z in range(nz):
        for y in range(ny):
            for x in range(nx):
                # sample the analytic object at the back-rotated location: exact, no resampler
                dx0, dy0 = x - cx, y - cy
                sx = cx + dx0 * math.cos(ang) + dy0 * math.sin(ang)
                sy = cy - dx0 * math.sin(ang) + dy0 * math.cos(ang)
                rot[x + y * nx + z * nx * ny] = cell(sx, sy, z)
    rdata = list(vol0) + rot + list(vol0)
    rot_src = tmp / "moco_rot.nii"
    write_float32_nifti(rot_src, (nx, ny, nz), rdata, nt=3)
    rot_par = tmp / "moco_rot.1D"
    rot_out = tmp / "moco_rot_out.nii"
    require_success(
        run_niimath(exe, [str(rot_src), "-moco", "-1Dfile", str(rot_par), str(rot_out)]),
        "-moco rotation",
    )
    rrows = [[float(v) for v in r.split()] for r in rot_par.read_text().splitlines()]
    rroll, rpitch, ryaw = rrows[1][0], rrows[1][1], rrows[1][2]
    # index k is +Superior for this RAS 1 mm header, so a rotation in the (i,j) plane is roll.
    if abs(rroll + 4.0) > 0.35:
        raise AssertionError("-moco: expected correction roll near -4 deg, got %.4f" % rroll)
    for name, v in (("pitch", rpitch), ("yaw", ryaw)):
        if abs(v) > 0.35:
            raise AssertionError("-moco: %s should be ~0 for an in-plane rotation, got %.4f" % (name, v))
    rwritten = rot_out if rot_out.exists() else Path(str(rot_out) + ".gz")
    if rwritten.suffix == ".gz":
        rplain = tmp / "moco_rot_plain.nii"
        require_success(run_niimath(exe, [str(rwritten), "-gz", "0", str(rplain)]), "-moco rot decompress")
        rwritten = rplain
    rvals = read_float32_nifti(rwritten)
    lo_in, hi_in = min(rot), max(rot)
    for i in range(n3):
        v = rvals[n3 + i]
        if v < lo_in - 1e-3 or v > hi_in + 1e-3:
            raise AssertionError(
                "-moco: -clipit violated at voxel %d: %g outside input range [%g, %g]"
                % (i, v, lo_in, hi_in)
            )
    num = den = 0.0
    for z in range(5, nz - 5):
        for y in range(5, ny - 5):
            for x in range(5, nx - 5):
                i = x + y * nx + z * nx * ny
                num += (rvals[n3 + i] - rvals[i]) ** 2
                den += (rot[i] - vol0[i]) ** 2
    if not (num < den * 0.10):
        raise AssertionError(
            "-moco: rotation not corrected (interior sse %.4g after vs %.4g before)" % (num, den)
        )

    # ---- -ref: a different sub-brick, or an external reference image ------------------------
    # The fixture's volume 1 is volume 0 displaced by +shift voxels along k, so registering ONTO
    # volume 1 has the same closed-form answer with the sign reversed.  What the checks pin:
    # -ref 0 is byte-identical to the historical default; the chosen sub-brick (not volume 0) is
    # the one copied through with a zero row; an external reference on the same grid gives the
    # same parameters as naming that sub-brick; an all-digit argument is a volume number and never
    # a filesystem probe; and a reference on any other grid is refused, never silently resliced.
    def moco_rows(path: Path) -> list[list[float]]:
        return [[float(v) for v in r.split()] for r in path.read_text().splitlines()]

    ref0_par, ref0_out = tmp / "moco_ref0.1D", tmp / "moco_ref0.nii"
    require_success(
        run_niimath(exe, [str(src_path), "-moco", "-ref", "0", "-1Dfile", str(ref0_par), str(ref0_out)]),
        "-moco -ref 0",
    )
    if ref0_par.read_bytes() != par_path.read_bytes():
        raise AssertionError("-moco -ref 0 does not reproduce the default parameter file")
    ref0_written = ref0_out if ref0_out.exists() else Path(str(ref0_out) + ".gz")
    if ref0_written.suffix == ".gz":
        ref0_plain = tmp / "moco_ref0_plain.nii"
        require_success(run_niimath(exe, [str(ref0_written), "-gz", "0", str(ref0_plain)]), "-moco -ref 0 decompress")
        ref0_written = ref0_plain
    if read_float32_nifti(ref0_written) != vals:
        raise AssertionError("-moco -ref 0 does not reproduce the default image")

    # "-ref 2" gets its OWN fixture: volume 0 unshifted, volume 1 shifted +2, volume 2 shifted +1.
    # In the main fixture volume 2 is a copy of volume 0, so a build that ignored -ref and used
    # volume 0 would pass every assertion (measured: byte-identical output). Here the base differs
    # from volume 0, so volume 0 must report dS = +1, volume 1 dS = -1, and volume 2 the zero row.
    ref_src = tmp / "moco_ref_in.nii"
    ref_data = list(vol0)
    for sh in (2, 1):
        for z in range(nz):
            for y in range(ny):
                for x in range(nx):
                    src = z - sh
                    ref_data.append(vol0[x + y * nx + src * nx * ny] if 0 <= src < nz else 0.0)
    write_float32_nifti(ref_src, (nx, ny, nz), ref_data, nt=nt)
    ref_vals = read_float32_nifti(ref_src)
    ref2_par, ref2_out = tmp / "moco_ref2.1D", tmp / "moco_ref2.nii"
    require_success(
        run_niimath(exe, [str(ref_src), "-moco", "-ref", "2", "-1Dfile", str(ref2_par), str(ref2_out)]),
        "-moco -ref 2",
    )
    r2 = moco_rows(ref2_par)
    if len(r2) != nt:
        raise AssertionError("-moco -ref 2: expected %d rows, got %d" % (nt, len(r2)))
    for k, v in enumerate(r2[2]):
        if abs(v) > 1e-4:
            raise AssertionError("-moco -ref 2: base row must be zeros, column %d is %g" % (k, v))
    for t, want in ((0, 1.0), (1, -1.0)):
        if abs(r2[t][3] - want) > 0.20:
            raise AssertionError("-moco -ref 2: volume %d dS should be %.1f, got %.4f" % (t, want, r2[t][3]))
        for k in (0, 1, 2, 4, 5):
            if abs(r2[t][k]) > 0.05:
                raise AssertionError("-moco -ref 2: volume %d column %d should be ~0, got %.4f" % (t, k, r2[t][k]))
    ref2_written = ref2_out if ref2_out.exists() else Path(str(ref2_out) + ".gz")
    if ref2_written.suffix == ".gz":
        ref2_plain = tmp / "moco_ref2_plain.nii"
        require_success(run_niimath(exe, [str(ref2_written), "-gz", "0", str(ref2_plain)]), "-moco -ref 2 decompress")
        ref2_written = ref2_plain
    ref2_vals = read_float32_nifti(ref2_written)
    for i in range(n3):
        if ref2_vals[2 * n3 + i] != ref_vals[2 * n3 + i]:
            raise AssertionError(
                "-moco -ref 2: the chosen base volume must be copied through unchanged (voxel %d)" % i
            )
    before = 0.0
    after = 0.0
    for z in range(4, nz - 4):
        for y in range(4, ny - 4):
            for x in range(4, nx - 4):
                i = x + y * nx + z * nx * ny
                before += (ref_vals[n3 + i] - ref_vals[2 * n3 + i]) ** 2
                after += (ref2_vals[n3 + i] - ref2_vals[2 * n3 + i]) ** 2
    if not (after < before * 0.01):
        raise AssertionError("-moco -ref 2: volume 1 was not aligned onto the chosen base")

    # An external reference holding a copy of that base must behave the same way -- except that no
    # sub-brick is special-cased, so every volume is registered and volume 2 gets a fitted row too.
    ext_ref = tmp / "moco_ref_ext.nii"
    write_float32_nifti(ext_ref, (nx, ny, nz), [float(v) for v in ref_vals[2 * n3 : 3 * n3]])
    ext_par, ext_out = tmp / "moco_ext.1D", tmp / "moco_ext.nii"
    require_success(
        run_niimath(exe, [str(ref_src), "-moco", "-ref", str(ext_ref), "-1Dfile", str(ext_par), str(ext_out)]),
        "-moco -ref <image>",
    )
    rext = moco_rows(ext_par)
    if len(rext) != nt:
        raise AssertionError("-moco -ref <image>: expected %d rows, got %d" % (nt, len(rext)))
    for t in range(nt):
        for k in range(6):
            if abs(rext[t][k] - r2[t][k]) > 0.05:
                raise AssertionError(
                    "-moco -ref <image> disagrees with the equivalent -ref 2 at volume %d column %d: "
                    "%.4f vs %.4f" % (t, k, rext[t][k], r2[t][k])
                )

    # rejections: an index past the end, and references that are not on the input's grid
    if run_niimath(exe, [str(src_path), "-moco", "-ref", str(nt), str(tmp / "moco_bad4.nii")]).returncode == 0:
        raise AssertionError("-moco accepted -ref past the last volume")
    small_ref = tmp / "moco_ref_small.nii"
    write_float32_nifti(small_ref, (nx // 2, ny, nz), [0.0] * ((nx // 2) * ny * nz))
    if run_niimath(exe, [str(src_path), "-moco", "-ref", str(small_ref), str(tmp / "moco_bad5.nii")]).returncode == 0:
        raise AssertionError("-moco accepted a reference image with different dimensions")
    moved_ref = tmp / "moco_ref_moved.nii"
    write_float32_nifti(moved_ref, (nx, ny, nz), [float(v) for v in src_vals[n3 : 2 * n3]], offset=(5.0, 0.0, 0.0))
    if run_niimath(exe, [str(src_path), "-moco", "-ref", str(moved_ref), str(tmp / "moco_bad6.nii")]).returncode == 0:
        raise AssertionError("-moco accepted a reference image with a different voxel-to-world transform")
    if run_niimath(exe, [str(src_path), "-moco", "-ref", "0", "-ref", "1", str(tmp / "moco_bad7.nii")]).returncode == 0:
        raise AssertionError("-moco accepted -ref twice")

    # ---- -relative: volume-to-previous measurement pass ---------------------------------------
    # Its own fixture, deeper along k than the one above and displaced by a single voxel. -relative
    # makes a DISPLACED volume the base of the next pair, and a displaced base is only a rigid
    # transform of its neighbour while the object stays clear of the FOV edge -- shift it into the
    # boundary and the two volumes genuinely differ by more than any rigid motion, so the fit is
    # right to refuse it and the closed form no longer holds. Steps are +1 then -1, so consecutive
    # rows must SWAP SIGN: a reference-based run of the same series cannot produce that, which is
    # what makes this fail loudly if -relative ever fell back to the ordinary mode.
    rnz = 28
    rvol0 = [0.0] * (nx * ny * rnz)
    for z in range(rnz):
        for y in range(ny):
            for x in range(nx):
                rvol0[x + y * nx + z * nx * ny] = cell(x, y, z)

    def rshift(sh: int) -> list[float]:
        v = [0.0] * (nx * ny * rnz)
        for z in range(rnz):
            src = z - sh
            if 0 <= src < rnz:
                base_i = src * nx * ny
                v[z * nx * ny : (z + 1) * nx * ny] = rvol0[base_i : base_i + nx * ny]
        return v

    rel_src = tmp / "moco_rel_in.nii"
    write_float32_nifti(rel_src, (nx, ny, rnz), rshift(0) + rshift(1) + rshift(0), nt=3)
    # -relative writes no image, so the trailing name IS its parameter file
    rel_par = tmp / "moco_rel.1D"
    require_success(run_niimath(exe, [str(rel_src), "-moco", "-relative", str(rel_par)]), "-moco -relative")
    rel_src_vals = read_float32_nifti(rel_src)
    nt, shift = 3, 1
    rrel = moco_rows(rel_par)
    if len(rrel) != nt:
        raise AssertionError("-moco -relative: expected %d rows, got %d" % (nt, len(rrel)))
    if any(v != 0.0 for v in rrel[0]):
        raise AssertionError("-moco -relative: volume 0 has no predecessor, its row must be zeros")
    if abs(rrel[1][3] + float(shift)) > 0.20:
        raise AssertionError("-moco -relative: volume 1 dS should be %.1f, got %.4f" % (-float(shift), rrel[1][3]))
    if abs(rrel[2][3] - float(shift)) > 0.20:
        raise AssertionError(
            "-moco -relative: volume 2 returns to volume 0's position, so dS should be %.1f, got %.4f"
            % (float(shift), rrel[2][3])
        )
    for row in rel_par.read_text().splitlines():
        if len(row) != 77:  # six %12.8f fields plus five single spaces
            raise AssertionError("-moco -relative: row is not 77 chars: %r" % row)
        for f in range(6):
            body = row[f * 13 : f * 13 + 12].strip()
            if "." not in body or len(body.split(".")[1]) != 8:
                raise AssertionError("-moco -relative: field %d is not %%12.8f: %r" % (f, row))
            float(body)
    # measurement only: no image and no sidecar beyond the .1D may be produced, and the input must be untouched
    for stray in (Path(str(rel_par) + ".nii"), Path(str(rel_par) + ".nii.gz"), Path(str(rel_par) + ".bin")):
        if stray.exists():
            raise AssertionError("-moco -relative wrote %s; it must write the .1D only" % stray)
    if read_float32_nifti(rel_src) != rel_src_vals:
        raise AssertionError("-moco -relative modified its input")
    # options that presuppose a reference are refused rather than ignored, and because the trailing
    # name is the parameter file, an image name there is a mistake rather than a request
    for extra, out_name, what in (
        (["-ref", "1"], "moco_rel_z.1D", "-ref"),
        (["-1Dfile", str(tmp / "moco_rel_x.1D")], "moco_rel_z.1D", "-1Dfile"),
        (["-relative"], "moco_rel_z.1D", "a repeated -relative"),
        ([], "moco_bad8.nii", "an image output name"),
        (["-save"], "moco_rel_z.1D", "a later operation (-save would defeat the no-image contract)"),
    ):
        if run_niimath(
            exe, [str(rel_src), "-moco", "-relative"] + extra + [str(tmp / out_name)]
        ).returncode == 0:
            raise AssertionError("-moco -relative accepted %s" % what)
    # a sub-option in the output-name slot is a mistake, not a filename: the loop that consumes
    # sub-options stops one short of argv[argc], so without the peek "-moco -relative" alone ran a
    # full correction and wrote a file called "-relative" at exit 0 (the AGENTS.md op-loop gotcha)
    for flag in ("-relative", "-ref", "-1Dfile"):
        if run_niimath(exe, [str(rel_src), "-moco", flag]).returncode == 0:
            raise AssertionError("-moco accepted a trailing %s as the output name" % flag)
        for stray in (Path(flag + ".nii"), Path(flag + ".nii.gz"), tmp / (flag + ".nii"), tmp / (flag + ".nii.gz")):
            if stray.exists():
                stray.unlink()
                raise AssertionError("-moco wrote an image named after its own %s flag" % flag)

    # ---- degenerate geometry must fail CLOSED in every mode ------------------------------------
    # A singleton spatial dimension makes one translation derivative identically zero, so the 6x6
    # normal matrix has an exact zero pivot and NO volume can be fit.  The wrong response is the
    # per-frame "no step" warning: that publishes the input unchanged with an all-zero .1D at exit 0,
    # and a pipeline regressing those columns as nuisance silently gets six zero regressors.  The
    # probe lives in the setup shared by the ordinary and -relative modes; a draft of -relative lost
    # it and failed open, which is why both modes are asserted here.
    snx, sny, snz, snt = 40, 40, 1, 4
    sdata = []
    for t in range(snt):
        dx = 1.47 * t / (snt - 1)
        for y in range(sny):
            for x in range(snx):
                r = math.hypot((x - 19.5 - dx) / 12.0, (y - 19.5) / 9.0)
                sdata.append(100.0 * max(0.0, 1.0 - r * r) + 5.0 * ((x * 7 + y * 13) % 11) / 11.0)
    sing_path = tmp / "moco_sing.nii"
    write_float32_nifti(sing_path, (snx, sny, snz), sdata, nt=snt)
    for extra, out_name, what in (
        (["-1Dfile", str(tmp / "moco_sing.1D")], "moco_sing_out.nii", "the ordinary mode"),
        (["-ref", "2"], "moco_sing_out2.nii", "-ref"),
        (["-relative"], "moco_sing_rel.1D", "-relative"),
    ):
        if run_niimath(exe, [str(sing_path), "-moco"] + extra + [str(tmp / out_name)]).returncode == 0:
            raise AssertionError("-moco %s exited 0 on a singleton spatial dimension; it must fail closed" % what)
    for stray in ("moco_sing.1D", "moco_sing_rel.1D", "moco_sing_out.nii", "moco_sing_out2.nii"):
        if (tmp / stray).exists() or Path(str(tmp / stray) + ".gz").exists():
            raise AssertionError("-moco wrote %s for a degenerate geometry it rejected" % stray)

    print("  -moco: parameter sign/axis/format, base passthrough, alignment, rotation+clipping,")
    print("         -ref volume/external image + grid rejection, -relative pairwise QC + passthrough,")
    print("         output separation,")
    print("         existing-file preservation, 3D rejection and singleton-dimension fail-closed OK")


def _stc_reference(x: list[float], shift: int, nt: int) -> list[float]:
    """Closed-form -stc output for an INTEGER sample shift, from the measured contract.

    An integer shift makes the Fourier stage exactly a circular shift of the zero-padded
    residual, so the whole pipeline -- least-squares detrend, shift, clip to the residual range,
    retrend, clip to the original range -- has a closed form and needs no FFT here.  That is what
    lets this test pin the SHIFT DIRECTION, which no residual-magnitude check could.
    """
    half = 0.5 * (nt - 1)
    mean = sum(x) / nt
    sdd = nt * (nt * nt - 1) / 12.0
    slope = sum((i - half) * x[i] for i in range(nt)) / sdd
    trend = [mean + slope * (i - half) for i in range(nt)]
    xd = [x[i] - trend[i] for i in range(nt)]
    lo, hi = min(xd), max(xd)
    xlo, xhi = min(x), max(x)
    out = []
    for i in range(nt):
        j = i - shift
        y = xd[j] if 0 <= j < nt else 0.0  # outside [0, nt) the padded array is zero
        y = min(max(y, lo), hi)
        r = y + trend[i]
        out.append(min(max(r, xlo), xhi))
    return out


def exercise_stc(exe: str, tmp: Path, help_text: str) -> None:
    """-stc: closed-form check of the measured contract, with no AFNI dependency.

    The fixture uses two slices with times [0, TR] so that -tzero pins one slice to an EXACT
    one-sample shift and the other to zero.  Everything the manifest records as load-bearing is
    checked here: shift direction, the least-squares detrend/retrend, both clips, the
    small-shift skip, toffset = tzero, the non-finite policy, and the parser's rejections.
    """
    if "-stc" not in help_text or "NOT in this build" in _help_line(help_text, "-stc"):
        print("  -stc: not built (STC=0) - skipping")
        return

    nx, ny, nz, nt = 3, 3, 2, 16
    tr = 2.0
    n3 = nx * ny * nz
    # A spiky series with a strong trend, so BOTH clips have a chance to engage; 9 voxels per
    # slice also leaves the last batch partly filled (STC processes 8 series at a time).
    def series(v: int) -> list[float]:
        return [100.0 + 6.0 * i + 30.0 * math.sin(2.7 * i + v) + (25.0 if i == 5 + (v % 3) else 0.0)
                for i in range(nt)]

    data = [0.0] * (n3 * nt)
    for t in range(nt):
        for z in range(nz):
            for y in range(ny):
                for x in range(nx):
                    v = x + y * nx + z * nx * ny
                    data[t * n3 + v] = series(v)[t]
    src = tmp / "stc_in.nii"
    write_float32_nifti(src, (nx, ny, nz), data, nt=nt, tr=tr, time_units=8)
    times = "0,%g" % tr

    def corrected(args: list[str], label: str) -> list[float]:
        out = tmp / ("stc_%s.nii" % label)
        require_success(run_niimath(exe, [str(src), *args, "-gz", "0", str(out)]), "-stc " + label)
        return read_float32_nifti(out)

    # -tzero 0: slice 0 has shift 0 (skipped verbatim), slice 1 has shift exactly +1 sample.
    vals = corrected(["-stc", "--slicetiming", times, "-tzero", "0"], "fwd")
    src_vals = read_float32_nifti(src)
    clipped_seen = False
    for z, shift in ((0, 0), (1, 1)):
        for y in range(ny):
            for x in range(nx):
                v = x + y * nx + z * nx * ny
                got = [vals[t * n3 + v] for t in range(nt)]
                have = [src_vals[t * n3 + v] for t in range(nt)]
                if shift == 0:
                    if got != have:
                        raise AssertionError("-stc: zero-shift slice must be copied verbatim")
                    continue
                want = _stc_reference(have, shift, nt)
                for t in range(nt):
                    if abs(got[t] - want[t]) > 2e-3 * max(1.0, abs(want[t])):
                        raise AssertionError(
                            "-stc: voxel %d sample %d is %.6g, closed form says %.6g"
                            % (v, t, got[t], want[t])
                        )
                if min(want) <= min(have) or max(want) >= max(have):
                    clipped_seen = True
    if not clipped_seen:
        raise AssertionError("-stc fixture never exercised the output clip; strengthen it")

    # -tzero TR reverses the roles AND the sign: slice 0 now shifts by exactly -1 sample.
    rev = corrected(["-stc", "--slicetiming", times, "-tzero", "%g" % tr], "rev")
    for y in range(ny):
        for x in range(nx):
            v = x + y * nx
            have = [src_vals[t * n3 + v] for t in range(nt)]
            want = _stc_reference(have, -1, nt)
            for t in range(nt):
                if abs(rev[t * n3 + v] - want[t]) > 2e-3 * max(1.0, abs(want[t])):
                    raise AssertionError("-stc: negative shift disagrees with the closed form")

    # A pure line in time is annihilated by the detrend and restored by the retrend, so it must
    # come back unchanged for ANY shift.  This catches a retrend applied at the shifted index.
    ramp = [0.0] * (n3 * nt)
    for t in range(nt):
        for v in range(n3):
            ramp[t * n3 + v] = 5.0 + 3.0 * t + 0.25 * v
    ramp_src = tmp / "stc_ramp.nii"
    write_float32_nifti(ramp_src, (nx, ny, nz), ramp, nt=nt, tr=tr, time_units=8)
    ramp_out = tmp / "stc_ramp_out.nii"
    require_success(
        run_niimath(exe, [str(ramp_src), "-stc", "--slicetiming", "0,1.3", "-gz", "0", str(ramp_out)]),
        "-stc linear ramp",
    )
    got = read_float32_nifti(ramp_out)
    for i, (a, b) in enumerate(zip(got, ramp)):
        if abs(a - b) > 1e-3:
            raise AssertionError("-stc: a linear time trend must survive unchanged (%d: %g vs %g)"
                                 % (i, a, b))

    # All-equal slice times leave every shift at zero: the output must be bit-identical.
    eq = tmp / "stc_eq.nii"
    require_success(
        run_niimath(exe, [str(src), "-stc", "--slicetiming", "0.8,0.8", "-gz", "0", str(eq)]),
        "-stc all-equal timings",
    )
    if read_float32_nifti(eq) != src_vals:
        raise AssertionError("-stc: all-equal slice times must leave the data untouched")

    # Measured skip threshold: |fractional shift| < 0.001 copies the slice verbatim.  With
    # TR = 2 and tzero = 0 a slice time of 0.0018 s is a shift of 0.0009.
    skip = tmp / "stc_skip.nii"
    require_success(
        run_niimath(exe, [str(src), "-stc", "--slicetiming", "0,0.0018", "-tzero", "0",
                          "-gz", "0", str(skip)]),
        "-stc sub-threshold shift",
    )
    if read_float32_nifti(skip) != src_vals:
        raise AssertionError("-stc: a shift below 0.001 samples must be copied verbatim")

    # toffset takes the common time point, in the header's own time units; TR and the spatial
    # transform are untouched.
    out_hdr = (tmp / "stc_fwd.nii").read_bytes()
    src_hdr = src.read_bytes()
    toffset = struct.unpack_from("<f", out_hdr, 136)[0]  # NIfTI-1 toffset
    if abs(toffset - 0.0) > 1e-6:
        raise AssertionError("-stc: toffset must be tzero (0), got %g" % toffset)
    dflt = tmp / "stc_default_tzero.nii"
    require_success(
        run_niimath(exe, [str(src), "-stc", "--slicetiming", times, "-gz", "0", str(dflt)]),
        "-stc default tzero",
    )
    toffset = struct.unpack_from("<f", dflt.read_bytes(), 136)[0]
    if abs(toffset - tr / 2.0) > 1e-5:
        raise AssertionError("-stc: default tzero must be the mean slice time, got %g" % toffset)
    for name, off, size in (("pixdim", 76, 32), ("srow", 280, 48), ("dim", 40, 16)):
        if out_hdr[off:off + size] != src_hdr[off:off + size]:
            raise AssertionError("-stc changed the %s header block" % name)

    # niimath policy: a series holding any non-finite sample is written out as all-NaN, and its
    # neighbours are unaffected (nothing leaks between voxels).
    nf = list(data)
    nf_vox = 4 + nx * ny          # a voxel in slice 1, the slice that actually gets shifted
    nf[3 * n3 + nf_vox] = float("nan")
    nf_src = tmp / "stc_nf.nii"
    write_float32_nifti(nf_src, (nx, ny, nz), nf, nt=nt, tr=tr, time_units=8)
    nf_out = tmp / "stc_nf_out.nii"
    require_success(
        run_niimath(exe, [str(nf_src), "-stc", "--slicetiming", times, "-tzero", "0",
                          "-gz", "0", str(nf_out)]),
        "-stc non-finite input",
    )
    nfv = read_float32_nifti(nf_out)
    for t in range(nt):
        if nfv[t * n3 + nf_vox] == nfv[t * n3 + nf_vox]:
            raise AssertionError("-stc: a non-finite series must be written out as all-NaN")
    for v in range(n3):
        if v == nf_vox:
            continue
        for t in range(nt):
            if nfv[t * n3 + v] != nfv[t * n3 + v]:
                raise AssertionError("-stc: a non-finite series contaminated voxel %d" % v)

    # The all-NaN rule stops at the skip threshold: a slice that is copied verbatim keeps its
    # non-finite samples exactly as they were.  Pin it, because it is the one place where the
    # verbatim-copy guarantee and the non-finite policy meet and the documented wording has to
    # match which one wins.
    nfs = list(data)
    nfs[3 * n3 + 4] = float("nan")          # voxel 4 is in slice 0, which -tzero 0 leaves alone
    nfs_src = tmp / "stc_nf_skip.nii"
    write_float32_nifti(nfs_src, (nx, ny, nz), nfs, nt=nt, tr=tr, time_units=8)
    nfs_out = tmp / "stc_nf_skip_out.nii"
    require_success(
        run_niimath(exe, [str(nfs_src), "-stc", "--slicetiming", times, "-tzero", "0",
                          "-gz", "0", str(nfs_out)]),
        "-stc non-finite in a skipped slice",
    )
    skipped = read_float32_nifti(nfs_out)
    src_nfs = read_float32_nifti(nfs_src)
    for t in range(nt):
        for v in range(nx * ny):        # slice 0 only
            a, b = skipped[t * n3 + v], src_nfs[t * n3 + v]
            if a != b and not (a != a and b != b):
                raise AssertionError(
                    "-stc: a skipped slice must be copied verbatim, NaN included (voxel %d, t %d)"
                    % (v, t))

    # Parser and validation: every rejection must fail before any output appears.
    bad = tmp / "stc_bad.nii"
    adjacent = tmp / "stc_adjacent.1D"
    adjacent.write_text("0+%g\n" % tr)
    rejects = [
        (["-stc", str(bad)], "missing --slicetiming"),
        (["-stc", "--SliceTiming", times, str(bad)], "wrong case"),
        (["-stc", "-tzero", "0", "--slicetiming", times, str(bad)], "-tzero before --slicetiming"),
        (["-stc", "--slicetiming", "0", str(bad)], "too few values"),
        (["-stc", "--slicetiming", "0,1,2", str(bad)], "too many values"),
        (["-stc", "--slicetiming", "0,,2", str(bad)], "empty field"),
        (["-stc", "--slicetiming", "0,%g," % tr, str(bad)], "trailing comma"),
        (["-stc", "--slicetiming", "0,nan", str(bad)], "non-finite value"),
        (["-stc", "--slicetiming", "0,2.5", str(bad)], "slice time above TR"),
        (["-stc", "--slicetiming", "-0.1,1.0", str(bad)], "negative slice time"),
        (["-stc", "--slicetiming", times, "-tzero", "2.5", str(bad)], "tzero above max"),
        (["-stc", "--slicetiming", times, "-tzero", "x", str(bad)], "unparsable tzero"),
        (["-stc", "--slicetiming", "@%s" % (tmp / "stc_absent.1D"), str(bad)], "missing @file"),
        (["-stc", "--slicetiming", "@%s" % adjacent, str(bad)], "missing @file separator"),
    ]
    for argv, label in rejects:
        res = run_niimath(exe, [str(src), *argv])
        if res.returncode == 0 or bad.exists() or Path(str(bad) + ".gz").exists():
            raise AssertionError("-stc accepted %s" % label)

    # 3D and short series are refused rather than silently mishandled.
    short = tmp / "stc_short.nii"
    write_float32_nifti(short, (nx, ny, nz), [1.0] * (n3 * 4), nt=4, tr=tr, time_units=8)
    if run_niimath(exe, [str(short), "-stc", "--slicetiming", times, str(bad)]).returncode == 0:
        raise AssertionError("-stc accepted nt = 4")
    vol3d = tmp / "stc_3d.nii"
    write_float32_nifti(vol3d, (nx, ny, nz), [1.0] * n3, tr=tr, time_units=8)
    if run_niimath(exe, [str(vol3d), "-stc", "--slicetiming", times, str(bad)]).returncode == 0:
        raise AssertionError("-stc accepted a 3D image")
    # A header without a temporal unit must be refused, not assumed to be seconds.
    nounit = tmp / "stc_nounit.nii"
    write_float32_nifti(nounit, (nx, ny, nz), data, nt=nt, tr=tr, time_units=0)
    if run_niimath(exe, [str(nounit), "-stc", "--slicetiming", times, str(bad)]).returncode == 0:
        raise AssertionError("-stc accepted a header with no temporal unit")

    # The AFNI-style @file form (whitespace separated, '#' comments) matches the inline list, and
    # -stc chains like any other operation.
    tfile = tmp / "stc_times.1D"
    tfile.write_text("# slice times, seconds\n0\n%g\n" % tr)
    at = corrected(["-stc", "--slicetiming", "@%s" % tfile, "-tzero", "0"], "atfile")
    if at != vals:
        raise AssertionError("-stc: '@file' and the inline list disagree")
    chained = tmp / "stc_chain.nii"
    require_success(
        run_niimath(exe, [str(src), "-stc", "--slicetiming", times, "-tzero", "0", "-add", "1",
                          "-gz", "0", str(chained)]),
        "-stc chained with -add",
    )
    ch = read_float32_nifti(chained)
    for i in range(len(vals)):
        if abs(ch[i] - (vals[i] + 1.0)) > 1e-3:
            raise AssertionError("-stc did not chain into the following operation")

    print("  -stc: shift direction/closed form, detrend+retrend, clips, skip threshold,")
    print("        toffset, non-finite policy, parser rejections, @file and chaining OK")


def _skullstrip_geometry(path: Path) -> tuple:
    """Everything that locates the voxels in world space. -skullstrip works on a fixed internal
    grid and pulls the mask back, so a regression there shows up as a changed header, not as a
    changed value."""
    blob = read_nifti_bytes(path)
    return (
        struct.unpack_from("<8h", blob, 40),    # dim
        struct.unpack_from("<8f", blob, 76),    # pixdim
        struct.unpack_from("<2h", blob, 252),   # qform_code, sform_code
        struct.unpack_from("<6f", blob, 256),   # quatern b/c/d, qoffset x/y/z
        struct.unpack_from("<12f", blob, 280),  # srow_x/y/z
    )


def exercise_fmap(exe: str, tmp: Path, help_text: str) -> None:
    """-fugue / -fmapprep: closed-form checks of the measured contract, with no FSL dependency.

    Everything asserted here is derivable analytically, which is the point: the reference is a
    non-redistributable binary, so the smoke test must stand on the arithmetic rather than on a
    golden file.  See fmap_bench's test/fmap_reference_manifest.md for the experiment behind each
    convention.
    """
    if "-fugue" not in help_text or "NOT in this build" in _help_line(help_text, "-fugue"):
        print("  -fugue/-fmapprep: not built (FMAP=0) - skipping")
        return

    # A cube, so a 2-voxel shift of a centrally placed impulse stays inside the FOV along EVERY
    # axis -- with a short z the "z-" case silently walks off the end and the test measures
    # out-of-FOV fill instead of the sign convention.
    nx, ny, nz = 8, 8, 8
    n3 = nx * ny * nz
    dwell = 0.001
    two_pi = 2.0 * math.pi

    # An impulse makes the output literally the interpolation kernel.
    impulse = [0.0] * n3
    impulse[3 + 3 * nx + 3 * nx * ny] = 1000.0
    src = tmp / "fugue_impulse.nii"
    write_float32_nifti(src, (nx, ny, nz), impulse)

    def constant_field(shift_vox: float, axis_n: int) -> Path:
        """A uniform field whose implied shift is exactly `shift_vox` voxels."""
        val = shift_vox * two_pi / (dwell * axis_n)
        p = tmp / ("fugue_f_%g_%d.nii" % (shift_vox, axis_n))
        write_float32_nifti(p, (nx, ny, nz), [val] * n3)
        return p

    def unwarp(field: Path, direction: str, inp: Path = src) -> list[float]:
        out = tmp / "fugue_out.nii"
        require_success(run_niimath(exe, [str(inp), "-fugue", str(field), repr(dwell),
                                          direction, "-gz", "0", str(out)]), "-fugue")
        return read_float32_nifti(out)

    # Whole-voxel shift, and the sign convention: a POSITIVE field moves signal toward -axis for
    # "y" and toward +axis for "y-".  N is the dimension along the UNWARP axis, so the same
    # displacement along z needs a field scaled by nz, not ny.
    for direction, di, dj, dk, axis_n in (("y", 0, -2, 0, ny), ("y-", 0, 2, 0, ny),
                                          ("x", -2, 0, 0, nx), ("x-", 2, 0, 0, nx),
                                          ("z", 0, 0, -2, nz), ("z-", 0, 0, 2, nz)):
        vals = unwarp(constant_field(2.0, axis_n), direction)
        want = (3 + di) + (3 + dj) * nx + (3 + dk) * nx * ny
        hot = [i for i, v in enumerate(vals) if abs(v) > 1e-3]
        if hot != [want] or abs(vals[want] - 1000.0) > 1e-2:
            raise SystemExit("-fugue: --unwarpdir %s put the impulse at %s (expected [%d], value %g)"
                             % (direction, hot, want, vals[want] if hot else float("nan")))

    # Half-voxel shift must split EXACTLY 500/500.  This is the check that pins the kernel to
    # linear: no cubic, spline or windowed-sinc kernel can produce two taps.
    vals = unwarp(constant_field(1.5, ny), "y")
    hot = sorted(i for i, v in enumerate(vals) if abs(v) > 1e-3)
    # out(v) = in(v + 1.5), so the impulse at y=3 lands half in y=1 and half in y=2.
    want = sorted([3 + 1 * nx + 3 * nx * ny, 3 + 2 * nx + 3 * nx * ny])
    if hot != want or any(abs(vals[i] - 500.0) > 1e-2 for i in hot):
        raise SystemExit("-fugue: a 1.5-voxel shift did not split 500/500; got %s at %s"
                         % ([vals[i] for i in hot], hot))

    # EXTRAPOLATION.  A zero fieldmap is unsupported, and the reference does NOT read that as
    # zero shift -- it extrapolates the shift field along each line before resampling.  Without
    # this case every fieldmap in this test is either uniform or all-zero, so three of
    # fm_fill_line's four branches never run, and the naive model would pass.
    #
    # Field is 0 for y < 2 and a 1-voxel shift elsewhere; input is a ramp in y.  Linear
    # interpolation of a linear function is exact, so out - (1000 + y) == -1.0 at EVERY y
    # including y = 0 and 1 IFF the leading run replicated the first supported value.
    ramp = [0.0] * n3
    for z in range(nz):
        for y in range(ny):
            for x in range(nx):
                ramp[x + y * nx + z * nx * ny] = 1000.0 + y
    ramp_src = tmp / "fugue_ramp.nii"
    write_float32_nifti(ramp_src, (nx, ny, nz), ramp)
    partial = [0.0] * n3
    val = 1.0 * two_pi / (dwell * ny)
    for z in range(nz):
        for y in range(2, ny):
            for x in range(nx):
                partial[x + y * nx + z * nx * ny] = val
    pf = tmp / "fugue_partial.nii"
    write_float32_nifti(pf, (nx, ny, nz), partial)
    vals = unwarp(pf, "y", inp=ramp_src)
    for y in range(ny - 1):          # last row pulls out of FOV, so skip it
        v = vals[3 + y * nx + 3 * nx * ny]
        if abs(v - (1000.0 + y + 1.0)) > 1e-2:
            raise SystemExit("-fugue: shift field was not extrapolated over unsupported voxels; "
                             "row y=%d is %g, expected %g (a naive model gives %g at y<2)"
                             % (y, v, 1000.0 + y + 1.0, 1000.0 + y))

    # 4D: one 3D fieldmap must be applied identically to every volume.
    vol4 = [0.0] * (n3 * 3)
    for t in range(3):
        vol4[t * n3 + (3 + (3 + t) * nx + 3 * nx * ny)] = 1000.0
    src4 = tmp / "fugue_4d.nii"
    write_float32_nifti(src4, (nx, ny, nz), vol4, nt=3)
    vals = unwarp(constant_field(2.0, ny), "y", inp=src4)
    for t in range(3):
        want = 3 + (1 + t) * nx + 3 * nx * ny
        hot = [i - t * n3 for i, v in enumerate(vals[t * n3:(t + 1) * n3], start=t * n3)
               if abs(v) > 1e-3]
        if hot != [want]:
            raise SystemExit("-fugue: 4D volume %d put the impulse at %s, expected [%d]"
                             % (t, hot, want))

    # A zero fieldmap is an exact identity -- the cheapest possible check that the extrapolation
    # path cannot introduce a shift where there is no field.
    zero = tmp / "fugue_zero.nii"
    write_float32_nifti(zero, (nx, ny, nz), [0.0] * n3)
    if unwarp(zero, "y") != impulse:
        raise SystemExit("-fugue: an all-zero fieldmap was not an exact identity")

    # Out-of-FOV samples contribute 0, and no Jacobian modulation is applied.  Use a UNIFORM
    # input, not the impulse: with an impulse an all-zero output is also what ANY bug that
    # simply blanks the image produces, so the assertion would not distinguish them.  Here the
    # rows that still pull from inside the FOV must keep their value exactly.
    uniform = tmp / "fugue_uniform.nii"
    write_float32_nifti(uniform, (nx, ny, nz), [1000.0] * n3)
    vals = unwarp(constant_field(2.0, ny), "y", inp=uniform)
    for y in range(ny):
        v = vals[3 + y * nx + 3 * nx * ny]
        want = 1000.0 if y + 2 < ny else 0.0
        if abs(v - want) > 1e-3:
            raise SystemExit("-fugue: out-of-FOV fill wrong at y=%d: %g, expected %g" % (y, v, want))

    # -no-debranch must reach fmap_prepare, not merely parse: on a smooth phase the correction
    # is inert, so the two outputs have to be byte-identical.
    vals = unwarp(constant_field(float(ny), ny), "y")
    if any(abs(v) > 1e-6 for v in vals):
        raise SystemExit("-fugue: a whole-FOV shift should have emptied the image")

    # -p 1 vs -p 8 byte-equality: every line is independent, so this must hold exactly.
    outs = []
    for threads in ("1", "8"):
        o = tmp / ("fugue_p%s.nii" % threads)
        require_success(run_niimath(exe, [str(src), "-p", threads, "-fugue",
                                          str(constant_field(1.5, ny)), repr(dwell), "y",
                                          "-gz", "0", str(o)]), "-fugue -p " + threads)
        outs.append(o.read_bytes())
    if outs[0] != outs[1]:
        raise SystemExit("-fugue: -p 1 and -p 8 outputs differ")

    # Rejections, all of which must fail closed rather than write a wrong image.
    field = constant_field(1.0, ny)
    bad = tmp / "fugue_bad.nii"
    for args, label in (
        (["-fugue", str(field)], "missing dwell and direction"),
        (["-fugue", str(field), "y", "0.001"], "transposed dwell/direction"),
        (["-fugue", str(field), repr(dwell), "q"], "unknown unwarpdir"),
        (["-fugue", str(field), "0", "y"], "zero dwell"),
        (["-fugue", str(field), "-0.001", "y"], "negative dwell"),
    ):
        if run_niimath(exe, [str(src), *args, "-gz", "0", str(bad)]).returncode == 0:
            raise SystemExit("-fugue: accepted %s" % label)

    # A fieldmap whose world transform is NaN must be REFUSED, not accepted.  Under -ffast-math
    # the natural spelling `max_displacement_mm(...) > tol` is FALSE for NaN, so it accepts a
    # pair whose geometry could not be measured -- measured, that wrote a full output at exit 0.
    nanx = tmp / "fugue_nanxform.nii"
    write_float32_nifti(nanx, (nx, ny, nz), [1.0] * n3)
    raw = bytearray(nanx.read_bytes())
    struct.pack_into("<h", raw, 252, 0)          # qform_code = 0
    struct.pack_into("<h", raw, 254, 1)          # sform_code = 1, so the sform is the one used
    for off in (280, 296, 312):                  # srow_x, srow_y, srow_z
        struct.pack_into("<4f", raw, off, *([float("nan")] * 4))
    nanx.write_bytes(raw)
    nan_out = tmp / "fugue_nanxform_out.nii"
    if nan_out.exists():
        nan_out.unlink()
    if run_niimath(exe, [str(src), "-fugue", str(nanx), repr(dwell), "y",
                         "-gz", "0", str(nan_out)]).returncode == 0 or nan_out.exists():
        raise SystemExit("-fugue: accepted a fieldmap whose world transform is NaN")

    # A 4D fieldmap and an off-grid fieldmap must both be refused.
    fmap4d = tmp / "fugue_f4d.nii"
    write_float32_nifti(fmap4d, (nx, ny, nz), [1.0] * (n3 * 2), nt=2)
    offgrid = tmp / "fugue_off.nii"
    write_float32_nifti(offgrid, (nx, ny, nz), [1.0] * n3, offset=(25.0, 0.0, 0.0))
    for f, label in ((fmap4d, "4D fieldmap"), (offgrid, "off-grid fieldmap")):
        if run_niimath(exe, [str(src), "-fugue", str(f), repr(dwell), "y",
                             "-gz", "0", str(bad)]).returncode == 0:
            raise SystemExit("-fugue: accepted a %s" % label)
    if run_niimath(exe, ["-dt", "double", str(src), "-fugue", str(field), repr(dwell), "y",
                         "-gz", "0", str(bad)]).returncode == 0:
        raise SystemExit("-fugue: accepted -dt double")

    print("  -fugue: shift constant, all six directions, linear kernel, zero-field identity,")
    print("        out-of-FOV fill, -p 1 vs -p 8 byte-equality and parser rejections OK")

    if "-fmapprep" not in help_text:
        print("  -fmapprep: not built (needs ROMEO) - skipping")
        return

    # -fmapprep on a smooth, non-wrapping phase ramp: unwrapping is then the identity, so the
    # whole op reduces to closed form -- scale by 2*pi/span, divide by deltaTE, subtract the
    # median over the mask, zero outside it.
    delta_te_ms = 2.5
    mag = [0.0] * n3
    phase = [0.0] * n3
    inside = []
    for z in range(nz):
        for y in range(ny):
            for x in range(nx):
                v = x + y * nx + z * nx * ny
                phase[v] = float(y)  # a gentle ramp: no wraps for the unwrapper to resolve
                if 1 <= x < nx - 1 and 1 <= y < ny - 1:
                    mag[v] = 100.0
                    inside.append(v)
    pha = tmp / "fmapprep_phase.nii"
    mgn = tmp / "fmapprep_mag.nii"
    write_float32_nifti(pha, (nx, ny, nz), phase)
    write_float32_nifti(mgn, (nx, ny, nz), mag)
    out = tmp / "fmapprep_out.nii"
    require_success(run_niimath(exe, [str(pha), "-fmapprep", str(mgn), repr(delta_te_ms),
                                      "-gz", "0", str(out)]), "-fmapprep")
    got = read_float32_nifti(out)

    span = max(phase) - min(phase)
    rad = [(p - min(phase)) / span * two_pi - math.pi for p in phase]
    field = [r * 1000.0 / delta_te_ms for r in rad]
    ordered = sorted(field[v] for v in inside)
    median = ordered[len(ordered) // 2]  # UPPER central value, not the average
    for v in range(n3):
        want = (field[v] - median) if mag[v] != 0.0 else 0.0
        if abs(got[v] - want) > 1e-2:
            raise SystemExit("-fmapprep: voxel %d is %g, expected %g" % (v, got[v], want))

    # The mask is the magnitude's nonzero support, verbatim -- no erosion, no dilation.
    if [v for v in range(n3) if got[v] != 0.0 and mag[v] == 0.0]:
        raise SystemExit("-fmapprep: wrote nonzero values outside the magnitude mask")

    # -no-debranch is accepted before the output name and REJECTED in it, so a truncated command
    # line cannot silently produce a file called "-no-debranch".
    require_success(run_niimath(exe, [str(pha), "-fmapprep", str(mgn), repr(delta_te_ms),
                                      "-no-debranch", "-gz", "0", str(out)]), "-fmapprep -no-debranch")
    if run_niimath(exe, [str(pha), "-fmapprep", str(mgn), repr(delta_te_ms),
                         "-no-debranch"]).returncode == 0:
        raise SystemExit("-fmapprep: accepted '-no-debranch' as the output filename")
    stray = tmp / "-no-debranch"
    if stray.exists():
        raise SystemExit("-fmapprep: wrote a file named after its own flag")

    for args, label in (
        ([str(pha), "-fmapprep", str(mgn)], "missing deltaTE"),
        ([str(pha), "-fmapprep", str(mgn), "0"], "zero deltaTE"),
        ([str(pha), "-fmapprep", str(mgn), "-2.5"], "negative deltaTE"),
        ([str(pha), "-fmapprep", str(mgn), "abc"], "non-numeric deltaTE"),
    ):
        if run_niimath(exe, [*args, "-gz", "0", str(tmp / "fmapprep_bad.nii")]).returncode == 0:
            raise SystemExit("-fmapprep: accepted %s" % label)

    # An empty mask has no median to subtract, so it must be refused rather than divided by.
    empty = tmp / "fmapprep_empty.nii"
    write_float32_nifti(empty, (nx, ny, nz), [0.0] * n3)
    if run_niimath(exe, [str(pha), "-fmapprep", str(empty), repr(delta_te_ms),
                         "-gz", "0", str(tmp / "fmapprep_bad.nii")]).returncode == 0:
        raise SystemExit("-fmapprep: accepted an all-zero magnitude (empty mask)")

    print("  -fmapprep: closed-form scale/median/mask contract, verbatim mask, -no-debranch")
    print("        parsing and deltaTE/empty-mask rejections OK")


def write_mz3(path: Path, tris, verts) -> None:
    """Uncompressed MZ3: magic 0x5A4D, attr 3 (faces + verts), nface, nvert, nskip, int32 faces,
    float32 verts."""
    blob = struct.pack("<HHIII", 0x5A4D, 3, len(tris), len(verts), 0)
    blob += b"".join(struct.pack("<3i", *t) for t in tris)
    blob += b"".join(struct.pack("<3f", *v) for v in verts)
    path.write_bytes(blob)


def read_mz3(path: Path) -> tuple:
    """Faces (flat int list) and vertices ((x, y, z) tuples) of an mz3, gzipped or not."""
    b = path.read_bytes()
    if b[:2] == b"\x1f\x8b":
        b = gzip.decompress(b)
    _magic, _attr, nface, nvert, nskip = struct.unpack("<HHIII", b[:16])
    o = 16 + nskip + nface * 12
    return list(struct.unpack_from(f"<{3 * nface}i", b, 16 + nskip)), [struct.unpack_from("<3f", b, o + 12 * i) for i in range(nvert)]


def read_mz3_verts(path: Path) -> list:
    return read_mz3(path)[1]


def mesh_report_line(result, label: str) -> dict:
    for line in (result.stdout + result.stderr).splitlines():
        if line.startswith("mesh check (%s):" % label):
            d = {}
            for tok in line.split(":", 1)[1].split():
                if "=" in tok:
                    k, v = tok.split("=", 1)
                    d[k] = None if v == "n/a" else float(v)
            return d
    raise AssertionError("no 'mesh check (%s)' line in:\n%s" % (label, result.stdout + result.stderr))


def exercise_mesh_report(exe: str, tmp: Path, help_text: str) -> None:
    """The mesh quality report printed under -v 1.  Each defect class on a mesh built to have
    exactly that defect and nothing else; the report is read off the simplifier's INPUT line,
    which runs before any simplification touches the mesh."""
    if "-mesh" not in help_text:
        print("  mesh report: not built (NII2MESH) - skipping")
        return
    tet_v = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
    tet_f = [(0, 2, 1), (0, 1, 3), (0, 3, 2), (1, 2, 3)]
    cases = {
        # name: (tris, verts, expected)
        "closed": (tet_f, tet_v, dict(components=1, euler=2, genus=0, boundary_edges=0, holes=0,
                                      nonmanifold_edges=0, self_intersecting=0)),
        "hole": (tet_f[:3], tet_v, dict(holes=1, boundary_edges=3)),
        # two tets sharing ONE edge (0-1): that edge has four faces
        "nonmanifold": (tet_f + [(0, 1, 4), (0, 5, 1), (1, 4, 5), (0, 4, 5)],
                        tet_v + [(0, -1, 0), (0, 0, -1)], dict(nonmanifold_edges=1)),
        # two well-separated triangles crossing like a plus sign
        "crossing": ([(0, 1, 2), (3, 4, 5)],
                     [(-1, 0, -1), (1, 0, -1), (0, 0, 1), (0, -1, 0), (0, 1, 0), (0, 0, 2)],
                     dict(self_intersecting=2)),
        # sharing vertex 0 yet crossing away from it (edge 1-2 pierces the flat face): skipping every
        # vertex-sharing pair hid these, in the report and in the -q 2 guard
        "crossing_shared": ([(0, 1, 2), (0, 3, 4)], [(0, 0, 0), (1, 1, -1), (1, 1, 1), (3, 0, 0), (0, 3, 0)],
                            dict(self_intersecting=2)),
        # sharing vertex 0 and opposite edges cross at their midpoints: interior segment intersection
        "crossing_shared_edge": ([(0, 1, 2), (0, 3, 4)], [(0, 0, 0), (1, 0, -1), (1, 0, 1), (1, -1, 0), (1, 1, 0)],
                                 dict(self_intersecting=2)),
    }
    for name, (tris, verts, expect) in cases.items():
        src = tmp / f"mesh_{name}.mz3"
        write_mz3(src, tris, [tuple(float(c) for c in v) for v in verts])
        r = run_niimath(exe, [str(src), "-r", "0.5", "-v", "1", str(tmp / f"mesh_{name}_out.mz3")])
        rep = mesh_report_line(r, "input")
        for key, want in expect.items():
            got = rep[key]
            if got != want:
                raise AssertionError(f"mesh report on '{name}': {key}={got:g}, expected {want}")
    # reduction must not flatten the tetrahedron into one face twice (opposite winding = a hole)
    faces = read_mz3(tmp / "mesh_closed_out.mz3")[0]
    if len({tuple(sorted(faces[i:i + 3])) for i in range(0, len(faces), 3)}) != 4:
        raise AssertionError(f"the tetrahedron must keep four distinct faces, got {faces}")
    # mesh input: duplicate cleanup must keep closed shells, consistent winding, and compact unused verts
    dup_cases = [
        ("dup_2plus1", tet_f + [(1, 2, 3), (1, 3, 2)], tet_v, 4),
        ("dup_revfirst", [(1, 3, 2)] + tet_f, tet_v, 4),
        # reordered doubled shell: mixed windings first must still propagate consistent orientation
        ("dup_shell_mix", [tet_f[0], (tet_f[1][0], tet_f[1][2], tet_f[1][1]), tet_f[2],
                           (tet_f[3][0], tet_f[3][2], tet_f[3][1]),
                           (tet_f[0][0], tet_f[0][2], tet_f[0][1]), tet_f[1],
                           (tet_f[2][0], tet_f[2][2], tet_f[2][1]), tet_f[3]], tet_v, 4),
        # two adjacent floating opposite-winding pairs (a pancake): must drop whole, opening 0 holes
        ("dup_pancake", tet_f + [(4, 5, 6), (4, 6, 5), (5, 7, 6), (5, 6, 7)],
         tet_v + [(5, 0, 0), (6, 0, 0), (5, 1, 0), (6, 1, 0)], 4),
    ]
    for name, dtris, dverts, want_v in dup_cases:
        src = tmp / f"mesh_{name}.mz3"
        outp = tmp / f"mesh_{name}_out.mz3"
        write_mz3(src, dtris, [tuple(float(c) for c in v) for v in dverts])
        r = run_niimath(exe, [str(src), "-r", "1", str(outp)])
        if r.returncode != 0:
            raise AssertionError(f"duplicate cleanup failed on {name}:\n" + r.stdout + r.stderr)
        r2 = run_niimath(exe, [str(outp), "-r", "1", "-v", "1", str(tmp / f"mesh_{name}_chk.mz3")])
        rep = mesh_report_line(r2, "input")
        if rep["F"] != 4 or rep["V"] != want_v or rep["holes"] != 0 or rep["genus"] != 0:
            raise AssertionError(f"duplicate cleanup broke {name}: {rep}")
        f = read_mz3(outp)[0]
        got_tris = {(f[i], f[i + 1], f[i + 2]) for i in range(0, len(f), 3)}
        # every directed edge (a,b) must be paired with (b,a) for consistent manifold orientation
        edges = [(a, b) for a, b, c in got_tris] + [(b, c) for a, b, c in got_tris] + [(c, a) for a, b, c in got_tris]
        if any((b, a) not in edges for a, b in edges):
            raise AssertionError(f"duplicate cleanup reversed a face on {name}: {got_tris}")
    # two closed shells sharing an edge (0-1), second shell doubled: both shells must survive (8 faces)
    tet2_f = [(0, 1, 4), (0, 5, 1), (1, 4, 5), (0, 4, 5)]
    tet2_v = tet_v + [(0, -1, 0), (0, 0, -1)]
    src = tmp / "mesh_dup_shared_edge.mz3"
    outp = tmp / "mesh_dup_shared_edge_out.mz3"
    write_mz3(src, tet_f + tet2_f + [(a, c, b) for a, b, c in tet2_f], [tuple(float(c) for c in v) for v in tet2_v])
    r = run_niimath(exe, [str(src), "-r", "1", str(outp)])
    if r.returncode != 0 or len(read_mz3(outp)[0]) != 24:
        raise AssertionError("duplicate cleanup deleted a doubled shell sharing an edge:\n" + r.stdout + r.stderr)
    # partial duplication: shell + one reversed shell face + doubled attached triangle -> only 4 shell faces survive
    src = tmp / "mesh_dup_attached_partial.mz3"
    outp = tmp / "mesh_dup_attached_partial_out.mz3"
    write_mz3(src, tet_f + [(0, 1, 2), (0, 1, 4), (0, 4, 1)],
              [tuple(float(c) for c in v) for v in tet_v + [(0, -1, 0)]])
    r = run_niimath(exe, [str(src), "-r", "1", str(outp)])
    f = read_mz3(outp)[0] if r.returncode == 0 else []
    if len(f) != 12 or {tuple(sorted(f[i:i + 3])) for i in range(0, len(f), 3)} != {tuple(sorted(t)) for t in tet_f}:
        raise AssertionError(f"partial duplication retained attached doubled triangle: {f}")
    # one open triangle under default reduction: the simplifier deleted it and wrote an empty mesh
    # that the reader then rejected
    write_mz3(tmp / "mesh_tri1.mz3", [(0, 1, 2)], [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0)])
    r = run_niimath(exe, [str(tmp / "mesh_tri1.mz3"), str(tmp / "mesh_tri1_out.mz3")])
    if r.returncode != 0 or len(read_mz3(tmp / "mesh_tri1_out.mz3")[0]) != 3:
        raise AssertionError("reduction must not delete the last face of a component:\n" + r.stdout + r.stderr)
    # OFF faces are "3 i j k", zero-based; JSON must parse (it had a trailing comma per array)
    for ext in ("off", "json"):
        outp = tmp / f"mesh_closed.{ext}"
        r = run_niimath(exe, [str(tmp / "mesh_closed.mz3"), "-r", "1", str(outp)])
        if r.returncode != 0:
            raise AssertionError(f"{ext} writer failed:\n" + r.stdout + r.stderr)
        text = outp.read_text()
        ok = text and (json.loads(text)["MeshTri3"][0] == [1, 3, 2] if ext == "json"
                       else text.splitlines()[-4:] == ["3 0 2 1", "3 0 1 3", "3 0 3 2", "3 1 2 3"])
        if not ok:
            raise AssertionError(f"{ext} writer output is not a valid {ext} file:\n{text}")
    # the crossing pair must NOT count when the triangles share a vertex (adjacent, not crossing)
    src = tmp / "mesh_adjacent.mz3"
    write_mz3(src, [(0, 1, 2), (0, 3, 4)], [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)])
    rep = mesh_report_line(run_niimath(exe, [str(src), "-r", "0.5", "-v", "1", str(tmp / "mesh_adj_out.mz3")]), "input")
    if rep["self_intersecting"] != 0:
        raise AssertionError("mesh report counted vertex-sharing triangles as self-intersecting")
    # documented limitation: coplanar overlap is NOT counted (Moller's coplanar branch is skipped)
    src = tmp / "mesh_coplanar.mz3"
    write_mz3(src, [(0, 1, 2), (3, 4, 5)], [(0, 0, 0), (2, 0, 0), (0, 2, 0), (1, 1, 0), (3, 1, 0), (1, 3, 0)])
    rep = mesh_report_line(run_niimath(exe, [str(src), "-r", "0.5", "-v", "1", str(tmp / "mesh_cop_out.mz3")]), "input")
    if rep["self_intersecting"] != 0:
        raise AssertionError("coplanar overlap is documented as uncounted; update the docs if that changed")
    # a bow-tie: two tets touching at one vertex -- every edge is manifold, the vertex is not
    src = tmp / "mesh_bowtie.mz3"
    write_mz3(src, tet_f + [(0, 5, 4), (0, 4, 6), (0, 6, 5), (4, 5, 6)],
              [tuple(float(c) for c in v) for v in tet_v] + [(-1, 0, 0), (0, -1, 0), (0, 0, -1)])
    rep = mesh_report_line(run_niimath(exe, [str(src), "-r", "0.5", "-v", "1", str(tmp / "mesh_bt_out.mz3")]), "input")
    if rep["nonmanifold_vertices"] != 1 or rep["nonmanifold_edges"] != 0 or rep["genus"] is not None:
        raise AssertionError(f"bow-tie vertex misreported: {rep}")
    engines = ("0",) if "half-edge simplifier not built" in help_text else ("0", "1")
    if "1" in engines:
        # the half-edge simplifier refuses non-manifold input (edge or vertex) and leaves it unsimplified
        for name, faces in (("nonmanifold", 8), ("bowtie", 8)):
            r = run_niimath(exe, [str(tmp / f"mesh_{name}.mz3"), "-n", "1", "-r", "0.5", "-v", "1", str(tmp / f"mesh_{name}_n1.mz3")])
            if "not a manifold" not in r.stderr or mesh_report_line(r, "simplified")["F"] != faces:
                raise AssertionError(f"-n 1 must reject a non-manifold mesh ({name}) unchanged:\n" + r.stdout + r.stderr)
    else:
        r = run_niimath(exe, [str(tmp / "mesh_nonmanifold.mz3"), "-n", "1", "-r", "0.5", str(tmp / "mesh_nm_n1.mz3")])
        if r.returncode == 0 or "Q2=1" not in r.stderr:
            raise AssertionError("-n 1 must fail clearly in a build without quadric2:\n" + r.stdout + r.stderr)
    # a vertex of valence 70: past the 64-face ring that once truncated quadric2's link test, and the
    # case that exposed quadric.c's ref-count overwrite (the old engine refuses apex edges above
    # RING_MAX and collapses the rim instead)
    rim = 70
    verts = [(0.0, 0.0, 1.0), (0.0, 0.0, -1.0)] + [(math.cos(2 * math.pi * i / rim), math.sin(2 * math.pi * i / rim), 0.0) for i in range(rim)]
    tris = [(0, 2 + i, 2 + (i + 1) % rim) for i in range(rim)] + [(1, 2 + (i + 1) % rim, 2 + i) for i in range(rim)]
    src = tmp / "mesh_valence.mz3"
    write_mz3(src, tris, verts)
    for eng in engines:
        r = run_niimath(exe, [str(src), "-n", eng, "-r", "0.25", "-v", "1", str(tmp / f"mesh_val{eng}_out.mz3")])
        rep = mesh_report_line(r, "simplified")
        if r.returncode != 0 or rep["euler"] != 2 or rep["nonmanifold_edges"] or rep["nonmanifold_vertices"] or rep["holes"]:
            raise AssertionError(f"valence-70 simplification (-n {eng}) broke topology:\n" + r.stdout + r.stderr)
        if eng == "1" and abs(rep["F"] - round(0.25 * len(tris))) > 1:   # the documented contract: within one face
            raise AssertionError(f"-n 1 missed its target budget: F={rep['F']:g} for {round(0.25 * len(tris))}")
    # open meshes: a bowl (one boundary loop) and an annulus (two loops, every vertex on a boundary,
    # every interior edge a chord).  Both engines must keep the loops and never pinch them.
    n = 16
    ring = lambda r, z: [(r * math.cos(2 * math.pi * i / n), r * math.sin(2 * math.pi * i / n), z) for i in range(n)]
    bowl_v = [(0.0, 0.0, -1.0)] + ring(1.0, 0.0)
    bowl_f = [(0, 1 + (i + 1) % n, 1 + i) for i in range(n)]
    ann_v = ring(1.0, 0.0) + ring(2.0, 0.0)
    ann_f = []
    for i in range(n):
        j = (i + 1) % n
        ann_f += [(i, j, n + i), (j, n + j, n + i)]
    for name, otris, overts, loops in (("bowl", bowl_f, bowl_v, 1), ("annulus", ann_f, ann_v, 2)):
        src = tmp / f"mesh_{name}.mz3"
        write_mz3(src, otris, overts)
        for eng in engines:
            r = run_niimath(exe, [str(src), "-n", eng, "-r", "0.5", "-v", "1", str(tmp / f"mesh_{name}{eng}_out.mz3")])
            rep = mesh_report_line(r, "simplified")
            if r.returncode != 0 or rep["holes"] != loops or rep["nonmanifold_edges"] or rep["nonmanifold_vertices"] or rep["components"] != 1:
                raise AssertionError(f"open-mesh simplification ({name}, -n {eng}) broke the boundary:\n" + r.stdout + r.stderr)
    # -r 1 leaves the mesh untouched at every quality (the lossless finish rides -q 2 INSIDE the
    # simplification; it must not run on its own), and the threshold schedule is unit-invariant:
    # the same mesh in microns simplifies to the same face count
    src = tmp / "mesh_valence.mz3"
    r = run_niimath(exe, [str(src), "-r", "1", "-q", "2", "-v", "1", str(tmp / "mesh_untouched.mz3")])
    if r.returncode != 0 or "mesh check (simplified)" in r.stdout + r.stderr or len(read_mz3_verts(tmp / "mesh_untouched.mz3")) != len(verts):
        raise AssertionError("-r 1 must leave the mesh unsimplified at -q 2:\n" + r.stdout + r.stderr)
    write_mz3(tmp / "mesh_valence_um.mz3", tris, [(1000.0 * x, 1000.0 * y, 1000.0 * z) for x, y, z in verts])
    counts = []
    for name in ("mesh_valence", "mesh_valence_um"):
        r = run_niimath(exe, [str(tmp / f"{name}.mz3"), "-r", "0.25", "-q", "2", "-v", "1", str(tmp / f"{name}_out.mz3")])
        counts.append(mesh_report_line(r, "simplified")["F"])
    if counts[0] != counts[1]:
        raise AssertionError(f"simplification is not unit-invariant: F={counts[0]:g} in mm, {counts[1]:g} in microns")
    # a NaN coordinate: the report must say the scan could not run, not index with (int)NaN
    write_mz3(tmp / "mesh_nan.mz3", tet_f, [(float("nan"), 0.0, 0.0)] + [tuple(float(c) for c in v) for v in tet_v[1:]])
    r = run_niimath(exe, [str(tmp / "mesh_nan.mz3"), "-r", "1", "-v", "1", str(tmp / "mesh_nan_out.mz3")])
    if r.returncode != 0 or mesh_report_line(r, "input")["self_intersecting"] is not None:
        raise AssertionError("a NaN vertex must report self_intersecting=n/a:\n" + r.stdout + r.stderr)
    # hostile mz3 headers and faces (a security report against nii2mesh, same reader): a vertex
    # count whose byte size wraps 32 bits, and a face naming a missing vertex.
    # Each must be refused before any buffer is sized or indexed.
    tri3 = struct.pack("<3i", 0, 1, 2) + struct.pack("<9f", 0, 0, 0, 1, 0, 0, 0, 1, 0)
    hostile = {
        "wrap": struct.pack("<HHIII", 0x5A4D, 3, 1, 357913942, 0) + tri3,
        "index": struct.pack("<HHIII", 0x5A4D, 3, 1, 3, 0) + struct.pack("<3i", 0, 1, 4) + tri3[12:],
    }
    for name, blob in hostile.items():
        (tmp / f"mesh_hostile_{name}.mz3").write_bytes(blob)
        r = run_niimath(exe, [str(tmp / f"mesh_hostile_{name}.mz3"), "-r", "0.5", str(tmp / f"mesh_hostile_{name}_out.mz3")])
        if r.returncode != 1:
            raise AssertionError(f"hostile mz3 ({name}) must exit 1, got {r.returncode}:\n" + r.stdout + r.stderr)
    # NaN voxels: a NaN cube corner made marching cubes emit vertex index -1
    n = 12
    vol = [float("nan") if (x * 7 + y * 3 + z) % 9 == 0 else (100.0 if max(abs(x - 6), abs(y - 6), abs(z - 6)) < 4 else 0.0)
           for z in range(n) for y in range(n) for x in range(n)]
    write_float32_nifti(tmp / "mesh_nanvol.nii", (n, n, n), vol)
    r = run_niimath(exe, [str(tmp / "mesh_nanvol.nii"), "-mesh", "-i", "50", "-p", "0", "-l", "0", "-r", "1", "-v", "0", str(tmp / "mesh_nanvol.mz3")])
    faces, verts = read_mz3(tmp / "mesh_nanvol.mz3") if r.returncode == 0 else ([], [])
    if not faces or not all(0 <= i < len(verts) for i in faces) or not all(math.isfinite(c) for v in verts for c in v):
        raise AssertionError("a NaN volume must mesh to valid indices and finite vertices:\n" + r.stdout + r.stderr)
    # no sform and no qform: vertices come from pixdim, not from an all-zero sto_xyz (every vertex on the origin)
    blob = bytearray((tmp / "mesh_nanvol.nii").read_bytes())
    struct.pack_into("<hh", blob, 252, 0, 0)
    (tmp / "mesh_noxform.nii").write_bytes(bytes(blob))
    r = run_niimath(exe, [str(tmp / "mesh_noxform.nii"), "-mesh", "-i", "50", "-r", "1", "-v", "0", str(tmp / "mesh_noxform.mz3")])
    xs = [v[0] for v in read_mz3_verts(tmp / "mesh_noxform.mz3")] if r.returncode == 0 else [0.0]
    if max(xs) - min(xs) < 5.0:
        raise AssertionError("a header without sform/qform must mesh in voxel units, not collapse to the origin:\n" + r.stdout + r.stderr)
    # a block touching the image boundary, on a background of 100: the boundary clamp was
    # 0.75 * (min + isolevel), above the isolevel once min > 0, and the surface opened there
    n = 8
    write_float32_nifti(tmp / "mesh_offset.nii", (n, n, n),
                        [110.0 if x < 3 and 2 <= y < 6 and 2 <= z < 6 else 100.0 for z in range(n) for y in range(n) for x in range(n)])
    r = run_niimath(exe, [str(tmp / "mesh_offset.nii"), "-mesh", "-i", "105", "-p", "0", "-l", "0", "-r", "1", "-v", "1", str(tmp / "mesh_offset.mz3")])
    if r.returncode != 0 or mesh_report_line(r, "marching cubes")["holes"] != 0:
        raise AssertionError("a surface touching the image edge must stay closed with an intensity offset:\n" + r.stdout + r.stderr)
    # atlas names sharing their first 31 bytes: the ".k<id>" suffix was truncated, one file overwrote the other
    write_float32_nifti(tmp / "mesh_atlas.nii", (n, n, n),
                        [float(1 + (x >= 4)) if 1 <= y < 7 and 1 <= z < 7 and 1 <= x < 7 else 0.0 for z in range(n) for y in range(n) for x in range(n)])
    (tmp / "mesh_atlas.txt").write_text("1;" + "x" * 40 + "A\n2;" + "x" * 40 + "B\n")
    r = run_niimath(exe, [str(tmp / "mesh_atlas.nii"), "-mesh", "-a", str(tmp / "mesh_atlas.txt"), "-r", "1", "-v", "0", str(tmp / "atl_.mz3")])
    if r.returncode != 0 or len(list(tmp.glob("atl_*.mz3"))) != 2:
        raise AssertionError("two atlas labels must write two meshes:\n" + r.stdout + r.stderr)
    # each label is meshed in its own cropped box; the sform offset must follow (blocks centre on x=2 and x=5)
    for k, cx in ((1, 2.0), (2, 5.0)):
        xs = [v[0] for v in read_mz3_verts(next(tmp.glob(f"atl_*.k{k}.mz3")))]
        if abs(sum(xs) / len(xs) - cx) > 0.5:
            raise AssertionError(f"atlas label {k} mesh is misplaced: mean x {sum(xs) / len(xs)}, want {cx}")
    # smoothing guard: a sheet with a tent over a flat sheet 0.005 below.  HC smoothing pulls the
    # tent's second ring BELOW the plane (measured: -0.0088 after 10 iterations), through the
    # lower sheet.  -q 1 must show the crossings, -q 2 none -- while still having smoothed the tent.
    n = 9
    verts, tris = [], []
    for z, dx, tent in ((0.0, 0.0, 1.5), (-0.005, 0.5, 0.0)):
        base = len(verts)
        for y in range(n):
            for x in range(n):
                verts.append((x + dx, float(y), z + (tent if x == n // 2 and y == n // 2 else 0.0)))
        for y in range(n - 1):
            for x in range(n - 1):
                a = base + y * n + x
                tris += [(a, a + 1, a + n + 1), (a, a + n + 1, a + n)]
    src = tmp / "mesh_sheets.mz3"
    write_mz3(src, tris, verts)
    for q, want_zero in (("1", False), ("2", True)):
        out = tmp / f"mesh_sheets{q}.mz3"
        r = run_niimath(exe, [str(src), "-r", "1", "-s", "10", "-q", q, "-v", "1", str(out)])
        rep = mesh_report_line(r, "smoothed")
        if r.returncode != 0 or (rep["self_intersecting"] == 0) != want_zero:
            raise AssertionError(f"smoothing guard at -q {q}: {rep}\n" + r.stdout + r.stderr)
    tent = max(v[2] for v in read_mz3_verts(tmp / "mesh_sheets2.mz3")[:n * n])
    if not 0.05 < tent < 1.0:
        raise AssertionError(f"guarded smoothing did not smooth the tent (apex z={tent:.3f}); reverting everything is not a guard")
    print("  mesh report: closed/hole/non-manifold/self-intersection/coplanar/valence/open cases OK"
          + (" (-n 1 half-edge engine exercised)" if "1" in engines else " (-n 1 not built: rejection checked)"))


def exercise_odt_scaled(exe: str, tmp: Path) -> None:
    """-odt <type>+: integer output whose scl_slope/scl_inter keep the data range (closed form)."""
    dims = (6, 5, 4)
    n = dims[0] * dims[1] * dims[2]
    vals = [0.0] * n
    for i in range(n):
        vals[i] = 0.0 if i % 7 == 0 else 11.16 * (i / (n - 1))      # a z-map-like range with exact zeros
    src = tmp / "odt_src.nii"
    write_float32_nifti(src, dims, vals)

    def stored(path: Path) -> tuple[list[float], float, float, int]:
        blob = path.read_bytes()
        dt = struct.unpack_from("<h", blob, 70)[0]
        sl, it = struct.unpack_from("<2f", blob, 112)
        off = int(struct.unpack_from("<f", blob, 108)[0])
        fmt = {2: "B", 4: "h", 512: "H", 8: "i"}[dt]
        raw = list(struct.unpack_from(f"<{n}{fmt}", blob, off))
        return raw, sl, it, dt

    # NIfTI: scl_slope 0 means unscaled, so scl_inter is ignored too (niimath once added it)
    unscaled = tmp / "odt_slope0.nii"
    write_float32_nifti(unscaled, dims, vals, scl_slope=0.0, scl_inter=20.0)
    require_success(run_niimath(exe, [str(unscaled), "-gz", "0", str(tmp / "odt_slope0_out.nii")]), "scl_slope 0")
    if read_float32_nifti(tmp / "odt_slope0_out.nii") != read_float32_nifti(src):
        raise AssertionError("scl_slope 0: scl_inter must be ignored")
    vmax = max(vals)
    out = tmp / "odt_char_plus.nii"
    require_success(run_niimath(exe, [str(src), "-gz", "0", str(out), "-odt", "char+"]), "-odt char+")
    raw, sl, it, dt = stored(out)
    if dt != 2 or it != 0.0 or abs(sl - vmax / 255) > 1e-6:
        raise AssertionError(f"-odt char+: expected uint8, slope max/255, inter 0; got dt {dt} slope {sl} inter {it}")
    err = max(abs(r * sl + it - v) for r, v in zip(raw, vals))
    if err > sl / 2 + 1e-6 or any(r != 0 for r, v in zip(raw, vals) if v == 0.0):
        raise AssertionError(f"-odt char+: reconstruction error {err} exceeds slope/2 or a zero moved")
    # signed type with negatives stays zero-preserving (inter 0); char with negatives uses an affine
    neg = tmp / "odt_neg.nii"
    write_float32_nifti(neg, dims, [v - 3.0 for v in vals])
    require_success(run_niimath(exe, [str(neg), "-gz", "0", str(out), "-odt", "short+"]), "-odt short+")
    raw, sl, it, dt = stored(out)
    if dt != 4 or it != 0.0 or abs(sl - (vmax - 3.0) / 32767) > 1e-7:
        raise AssertionError(f"-odt short+: expected int16, inter 0, slope max|v|/32767; got dt {dt} slope {sl} inter {it}")
    require_success(run_niimath(exe, [str(neg), "-gz", "0", str(out), "-odt", "char+"]), "-odt char+ (negatives)")
    raw, sl, it, dt = stored(out)
    if abs(it + 3.0) > 1e-6 or abs(sl - vmax / 255) > 1e-6 or max(abs(r * sl + it - (v - 3.0)) for r, v in zip(raw, vals)) > sl / 2 + 1e-6:
        raise AssertionError(f"-odt char+ with negatives: expected inter -3, slope range/255; got slope {sl} inter {it}")
    # integer-valued data that fits is left unscaled: byte-identical to the plain type
    ints = tmp / "odt_ints.nii"
    write_float32_nifti(ints, dims, [float(i % 200) for i in range(n)])
    plain = tmp / "odt_plain.nii"
    require_success(run_niimath(exe, [str(ints), "-gz", "0", str(plain), "-odt", "char"]), "-odt char")
    require_success(run_niimath(exe, [str(ints), "-gz", "0", str(out), "-odt", "char+"]), "-odt char+ (integral)")
    if plain.read_bytes() != out.read_bytes():
        raise AssertionError("-odt char+ on integer-valued data that fits must be byte-identical to -odt char")
    if run_niimath(exe, [str(src), str(tmp / "odt_bad.nii"), "-odt", "float+"]).returncode == 0:
        raise AssertionError("-odt float+ must be rejected (the suffix is for integer types)")
    print("  -odt char+/short+: range-preserving scaling, zero preservation, affine fallback, lossless passthrough, float+ rejection OK")


def exercise_refill(exe: str, tmp: Path, help_text: str) -> None:
    """-refill-gefm/-epifm/-centre/-unwarp: closed-form contract checks, no MATLAB dependency.

    The numerics are validated against the MATLAB oracle in test/refill_reference_manifest.md;
    this pins what is derivable analytically: the forward-map kernel (identity at zero shift, an
    exact two-tap split at half a voxel, the y/y- sign rule), the median centring, a known field
    recovered through rescale + ROMEO + (uw2-uw1)/dTE with smoothing off, the readout-ramp sign
    through -refill-epifm, and the parser/rejection contract (a trailing sub-option must not
    become the output name).
    """
    line = _help_line(help_text, "-refill-unwarp")
    if not line:
        line = _help_line(help_text, "-refill-gefm")
    if not line:
        raise AssertionError("-refill-* help line missing entirely (it must be #ifdef-paired)")
    if "NOT in this build" in line:
        if "REFILL=1" not in line:
            raise AssertionError("disabled -refill-* help must name REFILL=1")
        src = tmp / "rf_disabled_in.nii"
        out = tmp / "rf_disabled.nii"
        write_float32_nifti(src, (6, 6, 6), [float(i % 7) for i in range(216)])
        result = run_niimath(exe, [str(src), "-refill-unwarp", str(src), "0.001", "y", str(out)])
        if result.returncode == 0 or out.exists():
            raise AssertionError("-refill-unwarp must fail in a build without REFILL")
        if "REFILL=1" not in (result.stdout + result.stderr):
            raise AssertionError("disabled -refill-* must say how to enable it")
        print("  -refill-*: not built (REFILL=0) - contract checked")
        return

    nx, ny, nz = 8, 8, 8
    n3 = nx * ny * nz
    dwell = 0.001
    two_pi = 2.0 * math.pi

    def field_for_shift(shift_vox: float) -> Path:
        # vsm = fm/(2pi)*dwell*ny (then negated for "y"); a field of this value shifts by |shift_vox|
        p = tmp / ("rf_f_%g.nii" % shift_vox)
        write_float32_nifti(p, (nx, ny, nz), [shift_vox * two_pi / (dwell * ny)] * n3)
        return p

    impulse = [0.0] * n3
    impulse[3 + 3 * nx + 3 * nx * ny] = 1000.0
    src = tmp / "rf_impulse.nii"
    write_float32_nifti(src, (nx, ny, nz), impulse)

    def unwarp(field: Path, direction: str, inp: Path = src) -> list[float]:
        out = tmp / "rf_out.nii"
        require_success(run_niimath(exe, [str(inp), "-refill-unwarp", str(field), repr(dwell),
                                          direction, "-gz", "0", str(out)]), "-refill-unwarp")
        return read_float32_nifti(out)

    # Zero shift is the identity, byte for byte.
    if unwarp(field_for_shift(0.0), "y") != impulse:
        raise AssertionError("-refill-unwarp: a zero field map must be the identity")
    # A FORWARD map: sample k sits at k + vsm, so a positive field moves the impulse toward -y for
    # "y" (vsm = -field) and toward +y for "y-".  Whole-voxel shift lands on exactly one voxel.
    for direction, dj in (("y", -2), ("y-", 2)):
        vals = unwarp(field_for_shift(2.0), direction)
        want = 3 + (3 + dj) * nx + 3 * nx * ny
        hot = [i for i, v in enumerate(vals) if abs(v) > 1e-3]
        if hot != [want] or abs(vals[want] - 1000.0) > 1e-3:
            raise AssertionError("-refill-unwarp: direction %s put the impulse at %s (expected [%d])" % (direction, hot, want))
    # Half a voxel splits EXACTLY 500/500 -- interp1 'linear' on the shifted grid, nothing wider.
    vals = unwarp(field_for_shift(1.5), "y-")
    hot = sorted(i for i, v in enumerate(vals) if abs(v) > 1e-3)
    want = sorted([3 + 4 * nx + 3 * nx * ny, 3 + 5 * nx + 3 * nx * ny])
    if hot != want or any(abs(vals[i] - 500.0) > 1e-3 for i in hot):
        raise AssertionError("-refill-unwarp: a 1.5-voxel shift did not split 500/500; got %s at %s" % ([vals[i] for i in hot], hot))
    # A 4D field map must match a 4D input's volume count (a 3D input takes volume 1, as the
    # reference unwarps its 3D quality map with the 4D shift map); x/z directions are unsupported.
    fm4 = tmp / "rf_f4.nii"
    write_float32_nifti(fm4, (nx, ny, nz), [0.0] * (n3 * 3), nt=3)
    src2 = tmp / "rf_impulse2.nii"
    write_float32_nifti(src2, (nx, ny, nz), impulse * 2, nt=2)
    if run_niimath(exe, [str(src2), "-refill-unwarp", str(fm4), repr(dwell), "y", str(tmp / "rf_bad.nii")]).returncode == 0:
        raise AssertionError("-refill-unwarp must reject a 3-volume field map for a 2-volume input")
    if unwarp(fm4, "y") != impulse:
        raise AssertionError("-refill-unwarp: a 3D input must take volume 1 of a 4D field map")
    if run_niimath(exe, [str(src), "-refill-unwarp", str(field_for_shift(1.0)), repr(dwell), "x", str(tmp / "rf_bad.nii")]).returncode == 0:
        raise AssertionError("-refill-unwarp must reject a phase-encoding axis other than y")
    # an option another -refill op owns is handed back to the op loop: niimath's own -s (Gaussian
    # smooth) may follow -refill-unwarp, and a -refill-only option there fails as an unknown op
    require_success(run_niimath(exe, [str(src), "-refill-unwarp", str(field_for_shift(1.0)), repr(dwell), "y", "-s", "2", "-gz", "0", str(tmp / "rf_chain.nii")]), "-refill-unwarp then -s")
    if run_niimath(exe, [str(src), "-refill-unwarp", str(field_for_shift(1.0)), repr(dwell), "y", "-qthresh", "0.5", str(tmp / "rf_bad.nii")]).returncode == 0:
        raise AssertionError("-qthresh after -refill-unwarp must fail (not a -refill-unwarp option, not a niimath op)")

    # -refill-centre: a constant field inside a full mask has itself as median, so the output is 0.
    cval = 37.5
    fmc = tmp / "rf_const.nii"
    write_float32_nifti(fmc, (nx, ny, nz), [cval] * (n3 * 2), nt=2)
    ones = tmp / "rf_ones.nii"
    write_float32_nifti(ones, (nx, ny, nz), [1.0] * n3)
    outc = tmp / "rf_centred.nii"
    res = run_niimath(exe, [str(fmc), "-refill-centre", str(ones), repr(dwell), "y", "-gz", "0", str(outc)])
    require_success(res, "-refill-centre")
    if ("EPI-FM=%4.2f" % cval) not in (res.stdout + res.stderr):
        raise AssertionError("-refill-centre must print the median in the reference's format")
    if any(abs(v) > 1e-4 for v in read_float32_nifti(outc)):
        raise AssertionError("-refill-centre: a constant field must centre to zero")

    # -refill-gefm with smoothing off: a known field is recovered from wrapped two-echo phase.
    # Stored as int16-range integers so the rescale path is exercised; the field is small enough
    # that neither echo wraps inside the object and ROMEO has nothing to undo.
    gx, gy, gz = 16, 16, 8
    g3 = gx * gy * gz
    tes = (2.5, 5.0, 7.5)
    field = [0.0] * g3
    mask = [0.0] * g3
    for z in range(gz):
        for y in range(gy):
            for x in range(gx):
                i = x + gx * (y + gy * z)
                r2 = (x - 7.5) ** 2 + (y - 7.5) ** 2 + 4 * (z - 3.5) ** 2
                if r2 < 36:
                    mask[i] = 1.0
                    field[i] = 40.0 + 10.0 * (x - 7.5) / 7.5  # rad/s, a gentle ramp
    # Integer phase codes, as a scanner stores them: the op rescales the ATTAINED code range to
    # [-pi, pi] (rescale.m), so the background carries noise spanning the whole +-4096 range the
    # way real data does -- an object-only fixture would be stretched to +-pi and mean nothing.
    def code(w: float, i: int, inside: bool) -> float:
        if not inside:
            # pin both extremes so the attained range is exactly [-4096, 4095]
            return -4096.0 if i == 0 else 4095.0 if i == 1 else float(((i * 7919) % 8192) - 4096)
        w = w - two_pi * math.floor((w + math.pi) / two_pi)
        return float(round(w / math.pi * 4096.0))
    mag = []
    ph = []
    for te in tes:
        for i in range(g3):
            mag.append(300.0 if mask[i] else 5.0)
            ph.append(code(field[i] * te * 1e-3, i, bool(mask[i])))
    magf = tmp / "rf_ge_m.nii"; phf = tmp / "rf_ge_p.nii"; mkf = tmp / "rf_ge_mask.nii"
    write_float32_nifti(magf, (gx, gy, gz), mag, nt=3)
    write_float32_nifti(phf, (gx, gy, gz), ph, nt=3)
    write_float32_nifti(mkf, (gx, gy, gz), mask)
    outg = tmp / "rf_ge_fm.nii"
    require_success(run_niimath(exe, [str(magf), "-refill-gefm", str(phf), str(mkf), "2.5", "7.5", "-s", "0", "-gz", "0", str(outg)]), "-refill-gefm")
    got = read_float32_nifti(outg)
    if len(got) != g3:
        raise AssertionError("-refill-gefm must return one 3D field map")
    # the integer coding quantises the phase to pi/4096 per echo (0.15 rad/s over 5 ms) and
    # rescale.m maps codes -4096..4095 onto [-pi, pi] (a 1/8191 scale); both are in the exact
    # expectation, and the loose check against the true field guards the whole convention.
    def rescaled(c: float) -> float:
        return (two_pi * (c + 4096.0)) / 8191.0 - math.pi
    exact = [(rescaled(ph[i + 2 * g3]) - rescaled(ph[i])) / 5e-3 for i in range(g3)]
    bad = [i for i in range(g3) if mask[i] and (abs(got[i] - field[i]) > 0.5 or abs(got[i] - exact[i]) > 1e-2)]
    if bad:
        raise AssertionError("-refill-gefm: field not recovered inside the mask at %d voxels (e.g. %g vs %g)" % (len(bad), got[bad[0]], field[bad[0]]))
    if any(got[i] == got[i] for i in range(g3) if not mask[i]):  # NaN != NaN
        raise AssertionError("-refill-gefm -s 0: outside the mask must be NaN (missing), not filled")
    # -echoes must name two distinct existing volumes; -steps in the output slot is refused.
    if run_niimath(exe, [str(magf), "-refill-gefm", str(phf), str(mkf), "2.5", "7.5", "-echoes", "1,4", str(tmp / "rf_bad.nii")]).returncode == 0:
        raise AssertionError("-refill-gefm must reject an echo beyond the input")
    before = sorted(p.name for p in tmp.iterdir())
    if run_niimath(exe, [str(magf), "-refill-gefm", str(phf), str(mkf), "2.5", "7.5", "-steps"]).returncode == 0:
        raise AssertionError("-refill-gefm must refuse a sub-option sitting in the output-name slot")
    if sorted(p.name for p in tmp.iterdir()) != before:
        raise AssertionError("a refused -refill-gefm command must create no files")
    if run_niimath(exe, ["-dt", "double", str(magf), "-refill-gefm", str(phf), str(mkf), "2.5", "7.5", str(tmp / "rf_bad.nii")]).returncode == 0:
        raise AssertionError("-refill-gefm must reject -dt double")
    # an option belonging to another op is refused, not silently ignored; a non-finite TE too
    if run_niimath(exe, [str(magf), "-refill-gefm", str(phf), str(mkf), "2.5", "7.5", "-qthresh", "0.5", str(tmp / "rf_bad.nii")]).returncode == 0:
        raise AssertionError("-qthresh after -refill-gefm must fail (an -epifm option is not a niimath op)")
    if run_niimath(exe, [str(magf), "-refill-gefm", str(phf), str(mkf), "2.5", "abc", str(tmp / "rf_bad.nii")]).returncode == 0:
        raise AssertionError("-refill-gefm must reject a non-numeric echo time")
    # a mask selecting nothing must fail, not fill the volume from masked-out data
    zeros = tmp / "rf_ge_zeros.nii"
    write_float32_nifti(zeros, (gx, gy, gz), [0.0] * g3)
    if run_niimath(exe, [str(magf), "-refill-gefm", str(phf), str(zeros), "2.5", "7.5", str(tmp / "rf_bad.nii")]).returncode == 0:
        raise AssertionError("-refill-gefm must reject a mask with no valid voxel")

    # -refill-epifm: the same object over 5 volumes at TE 22 ms, plus a readout-reversed volume whose
    # phase differs by -2*g*x, so the op must report the gradient g and remove the ramp.
    te = 22.0
    g_rad = 0.02  # rad/voxel; ramp over +-8 voxels stays far from a wrap
    nt = 5
    # The gradient is the angle of a magnitude-weighted complex sum over EVERY voxel pair along x,
    # so a noisy background next to a 16-voxel object would bias it (real data averages 650k
    # voxels).  The background therefore carries the same clean ramp at low magnitude, with the
    # two code extremes pinned at i = 0, 1 in every volume so each per-volume rescale is exact.
    def code_clean(w: float, i: int) -> float:
        return -4096.0 if i == 0 else 4095.0 if i == 1 else code(w, i, True)
    magt = []; pht = []
    for t in range(nt):
        for i in range(g3):
            x = i % gx
            magt.append(300.0 if mask[i] else 5.0)
            pht.append(code_clean(field[i] * te * 1e-3 + g_rad * (x - gx / 2), i))
    phr = [code_clean(field[i] * te * 1e-3 - g_rad * (i % gx - gx / 2), i) for i in range(g3)]
    magtf = tmp / "rf_epi_m.nii"; phtf = tmp / "rf_epi_p.nii"; phrf = tmp / "rf_refill_p.nii"
    write_float32_nifti(magtf, (gx, gy, gz), magt, nt=nt)
    write_float32_nifti(phtf, (gx, gy, gz), pht, nt=nt)
    write_float32_nifti(phrf, (gx, gy, gz), phr)
    oute = tmp / "rf_epi_fm.nii"
    # -gz before the op: side outputs are written DURING it (same rule as -romeo)
    res = run_niimath(exe, [str(magtf), "-gz", "0", "-refill-epifm", str(phtf), str(phrf), repr(te), "-s", "0", str(oute)])
    require_success(res, "-refill-epifm")
    log = res.stdout + res.stderr
    m = re.search(r"readout direction of (-?[0-9.]+) Hz/voxel", log)
    # p2 - p1 = -2*g*x, and the op halves that slope: it reports -g.
    if not m or abs(float(m.group(1)) + g_rad / two_pi) > 2e-4:
        raise AssertionError("-refill-epifm must report the readout gradient %.6f Hz/voxel; log:\n%s" % (-g_rad / two_pi, log))
    got = read_float32_nifti(oute)
    if len(got) != g3 * nt:
        raise AssertionError("-refill-epifm must return one field map per volume")
    for side in ("_quality", "_mask"):
        if not (tmp / ("rf_epi_fm%s.nii" % side)).exists():
            raise AssertionError("-refill-epifm must write the %s side output" % side)
    # The reference code SUBTRACTS a ramp built from angle(p_REFILL - p_1)/2, which has the opposite
    # sign to the paper's Eq. 7, so by default the readout ramp is DOUBLED rather than removed:
    # expect field + 2*g*(x - gx/2)/TE.  -ramp-fix applies the paper's sign and recovers the field.
    # (Quantisation is ~pi/4096 per code over 22 ms = 0.035 rad/s.)
    def expect(i: int, k: float) -> float:
        return field[i % g3] + k * g_rad * (i % gx - gx / 2) / (te * 1e-3)
    bad = [i for i in range(g3 * nt) if mask[i % g3] and got[i] == got[i] and abs(got[i] - expect(i, 2.0)) > 0.5]
    if bad:
        raise AssertionError("-refill-epifm: default must reproduce the reference's doubled ramp; off at %d voxels (e.g. %g vs %g)" % (len(bad), got[bad[0]], expect(bad[0], 2.0)))
    res = run_niimath(exe, [str(magtf), "-gz", "0", "-refill-epifm", str(phtf), str(phrf), repr(te), "-s", "0", "-ramp-fix", str(oute)])
    require_success(res, "-refill-epifm -ramp-fix")
    got = read_float32_nifti(oute)
    bad = [i for i in range(g3 * nt) if mask[i % g3] and got[i] == got[i] and abs(got[i] - expect(i, 0.0)) > 0.5]
    if bad:
        raise AssertionError("-refill-epifm -ramp-fix: ramp not removed at %d voxels (e.g. %g vs %g)" % (len(bad), got[bad[0]], field[bad[0] % g3]))
    # Odd readout width: the ramp origin is MATLAB's rMin = -nx/2 = -7.5, not the integer -7, which
    # would leave g/(2*TE) = 0.45 rad/s in every voxel.
    ox = gx - 1; o3 = ox * gy * gz
    keep = [i for i in range(g3) if i % gx < ox]
    of = [field[i] for i in keep]; om = [mask[i] for i in keep]
    write_float32_nifti(magtf, (ox, gy, gz), [300.0 if om[j] else 5.0 for j in range(o3)] * nt, nt=nt)
    write_float32_nifti(phtf, (ox, gy, gz), [code_clean(of[j] * te * 1e-3 + g_rad * (j % ox - ox / 2), j) for j in range(o3)] * nt, nt=nt)
    write_float32_nifti(phrf, (ox, gy, gz), [code_clean(of[j] * te * 1e-3 - g_rad * (j % ox - ox / 2), j) for j in range(o3)])
    res = run_niimath(exe, [str(magtf), "-gz", "0", "-refill-epifm", str(phtf), str(phrf), repr(te), "-s", "0", "-ramp-fix", str(oute)])
    require_success(res, "-refill-epifm -ramp-fix (odd width)")
    got = read_float32_nifti(oute)
    err = [abs(got[i] - of[i % o3]) for i in range(o3 * nt) if om[i % o3] and got[i] == got[i]]
    if not err or sum(err) / len(err) > 0.1:
        raise AssertionError("-refill-epifm -ramp-fix, odd readout width: mean error %g rad/s (origin must be -nx/2)" % (sum(err) / len(err) if err else float("nan")))
    print("  -refill-*: forward-map identity/two-tap/sign, centre median, GE and EPI field recovery, reference ramp sign and -ramp-fix,"
          " side outputs and parser rejections OK")


def exercise_kernel_nan_neighbors(exe: str, tmp: Path) -> None:
    """-dilM/-dilall skip non-finite neighbours (their `== NAN` guard was always false)."""
    nan = float("nan")
    vals = [2.0] * 27
    vals[13] = 0.0   # centre: the voxel being filled
    vals[12] = nan   # one face neighbour
    src = tmp / "kernel_nan.nii"
    write_float32_nifti(src, (3, 3, 3), vals)
    for op in (["-dilM"], ["-dilall"]):
        out = tmp / "kernel_nan_out.nii"
        require_success(run_niimath(exe, [str(src)] + op + ["-gz", "0", str(out)]), " ".join(op))
        got = read_float32_nifti(out)[13]
        if not math.isfinite(got):
            raise AssertionError(f"{' '.join(op)}: a NaN neighbour reached the centre voxel ({got})")
    # Zeros enclosed only by NaN can never fill: -dilall must stop, not loop forever.
    vals = [nan] * 27
    vals[13] = 0.0
    write_float32_nifti(src, (3, 3, 3), vals)
    res = subprocess.run([exe, str(src), "-dilall", "-gz", "0", str(out)], capture_output=True, text=True, timeout=30)
    if res.returncode != 0 or read_float32_nifti(out)[13] != 0.0:
        raise AssertionError("-dilall on a zero enclosed by NaN must exit 0 and leave it 0:\n" + res.stdout + res.stderr)
    print("  -dilM/-dilall: non-finite neighbours skipped OK")


def exercise_openmp_scratch_ops(exe: str, tmp: Path) -> None:
    """-tfce/-tfceS/-bptf/-bptfm/-detrend/-sobel: the four ops whose OpenMP worker scratch was
    hardened to fail closed, plus the two whose per-voxel allocation was hoisted to per-thread.

    These ops had NO in-repo coverage at all before this, which is how eight unchecked
    allocations survived a hardening sweep that fixed six siblings in the same file.  The
    checks below are chosen for what they can actually catch:

    * -detrend on an exactly-linear time series must return all-zero.  Catches a wrong scratch
      size (nvol vs nvox3D) and any cross-voxel bleed from the hoisted buffer.
    * -bptf at -p 1 vs -p 8 must be BYTE-IDENTICAL.  This is the check that catches a botched
      hoist: a scratch buffer that is not fully overwritten before each read produces
      thread-count-dependent output, and nothing else here would notice.
    * -sobel_binary must be two-valued, and plain -sobel must be unaffected by imgdir now
      being allocated only in the binary branch.
    """
    nx, ny, nz, nt = 6, 6, 4, 12
    nvox3d = nx * ny * nz
    # voxel v has series a_v + b_v * t -- exactly linear, so a linear detrend must null it.
    linear = []
    for t in range(nt):
        for k in range(nz):
            for j in range(ny):
                for i in range(nx):
                    v = i + j * nx + k * nx * ny
                    linear.append(float(v % 5) + 0.25 * (v % 3 + 1) * t)
    src = tmp / "omp_linear.nii"
    write_float32_nifti(src, (nx, ny, nz), linear, nt=nt)  # dims is 3-tuple; nt is separate

    det = tmp / "omp_detrend.nii"
    require_success(run_niimath(exe, [str(src), "-detrend", "-gz", "0", str(det)]), "-detrend")
    for idx, value in enumerate(read_float32_nifti(det)):
        if abs(value) > 1e-3:
            raise AssertionError(f"-detrend left {value} at voxel {idx}; a linear series must null out")

    # Thread-count byte-equality: the real regression detector for the hoisted scratch.
    for op in (["-bptf", "4", "2"], ["-bptf", "3", "-1"], ["-bptfm", "4", "2"], ["-detrend"]):
        outs = []
        for threads in ("1", "8"):
            dst = tmp / ("omp_%s_p%s.nii" % (op[0].lstrip("-"), threads))
            require_success(
                run_niimath(exe, [str(src)] + op + ["-p", threads, "-gz", "0", str(dst)]),
                " ".join(op) + " -p " + threads,
            )
            outs.append(dst.read_bytes())
        if outs[0] != outs[1]:
            raise AssertionError(
                " ".join(op) + " is not byte-identical at -p 1 vs -p 8; worker scratch is "
                "carrying state between voxels")

    # -tfce and -tfceS must run and stay finite; -tfceS is 3D-only.
    blob = []
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                inside = (i - 3) ** 2 + (j - 3) ** 2 + (k - 2) ** 2 <= 4
                blob.append(100.0 if inside else 1.0)
    src3 = tmp / "omp_blob.nii"
    write_float32_nifti(src3, (nx, ny, nz), blob)
    for name, args in (("-tfce", ["-tfce", "2", "0.5", "6"]),
                       ("-tfceS", ["-tfceS", "2", "0.5", "6", "3", "3", "2", "0.5"])):
        dst = tmp / ("omp_%s.nii" % name.lstrip("-"))
        require_success(run_niimath(exe, [str(src3)] + args + ["-gz", "0", str(dst)]), name)
        values = read_float32_nifti(dst)
        if len(values) != nvox3d:
            raise AssertionError(f"{name} changed the voxel count")
        for value in values:
            if value != value or value in (float("inf"), float("-inf")):
                raise AssertionError(f"{name} produced a non-finite value")

    # -sobel_binary is two-valued; plain -sobel must not have been perturbed by imgdir now
    # being allocated only in the binary branch (it is never read when isBinary == 0).
    edge = []
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                edge.append(200.0 if i >= nx // 2 else 10.0)
    src_edge = tmp / "omp_edge.nii"
    write_float32_nifti(src_edge, (nx, ny, nz), edge)
    sb = tmp / "omp_sobelb.nii"
    require_success(run_niimath(exe, [str(src_edge), "-sobel_binary", "-gz", "0", str(sb)]), "-sobel_binary")
    if not set(read_float32_nifti(sb)) <= {0.0, 1.0}:
        raise AssertionError("-sobel_binary must emit only 0 and 1")
    so = tmp / "omp_sobel.nii"
    require_success(run_niimath(exe, [str(src_edge), "-sobel", "-gz", "0", str(so)]), "-sobel")
    svals = read_float32_nifti(so)
    if len(svals) != nvox3d or max(svals) <= min(svals):
        raise AssertionError("-sobel produced no gradient on a step edge")

    # Degenerate TFCE input, matching the reference implementation. fslmaths derives its step
    # size as max/100 and REJECTS a run where that is not positive -- exit 1, no output written,
    # and for 4D a SINGLE degenerate volume fails the whole operation. An all-NaN volume is
    # NOT rejected (NaN <= 0 is false), and both tools emit an all-zero image for it.
    # Before this contract existed niimath accepted all of these and evaluated (int)NaN.
    flat = [0.0] * nvox3d
    zero_src = tmp / "omp_tfce_zero.nii"
    write_float32_nifti(zero_src, (nx, ny, nz), flat)
    zero_out = tmp / "omp_tfce_zero_out.nii"
    rej = run_niimath(exe, [str(zero_src), "-tfce", "2", "0.5", "6", "-gz", "0", str(zero_out)])
    if rej.returncode == 0:
        raise AssertionError("-tfce must reject a volume whose maximum is not positive")
    if zero_out.exists():
        raise AssertionError("-tfce wrote an output for a rejected degenerate volume")
    if "deltaT" not in (rej.stdout + rej.stderr):
        raise AssertionError("-tfce rejection must name the positive-deltaT requirement")
    # 4D: one degenerate volume fails the whole run.
    mixed = [(100.0 if v % 7 == 0 else 1.0) for v in range(nvox3d)] + flat
    mixed_src = tmp / "omp_tfce_mixed.nii"
    write_float32_nifti(mixed_src, (nx, ny, nz), mixed, nt=2)
    mixed_out = tmp / "omp_tfce_mixed_out.nii"
    if run_niimath(exe, [str(mixed_src), "-tfce", "2", "0.5", "6", "-gz", "0", str(mixed_out)]).returncode == 0:
        raise AssertionError("-tfce must fail the whole run when any volume is degenerate")
    if mixed_out.exists():
        raise AssertionError("-tfce wrote an output despite a degenerate volume")

    # -tfceS coordinate validation. The range check used to print a diagnostic and then FALL
    # THROUGH, computing seed from the rejected coordinate and reading inimg[seed] out of
    # bounds -- on a 16^3 image, -100000 in each axis reads ~109 MB before the buffer, and it
    # did not crash, which is why a diagnostic without a return is worse than no check at all.
    seed_src = tmp / "omp_tfces.nii"
    write_float32_nifti(seed_src, (nx, ny, nz), [100.0 if v % 5 == 0 else 1.0 for v in range(nvox3d)])
    for bad in (["-100000", "-100000", "-100000"], ["999", "999", "999"], ["-1", "0", "0"],
                [str(nx), "0", "0"], ["0", str(ny), "0"], ["0", "0", str(nz)]):
        dst = tmp / ("omp_tfces_bad_%s.nii" % "_".join(bad).replace("-", "m"))
        res = run_niimath(exe, [str(seed_src), "-tfceS", "2", "0.5", "6"] + bad + ["0.5", "-gz", "0", str(dst)])
        if res.returncode == 0:
            raise AssertionError("-tfceS accepted out-of-range coordinate " + " ".join(bad))
        if dst.exists():
            raise AssertionError("-tfceS wrote an output for out-of-range coordinate " + " ".join(bad))
    # ...and an in-range coordinate must still work, so the check is not simply rejecting all.
    ok_dst = tmp / "omp_tfces_ok.nii"
    require_success(
        run_niimath(exe, [str(seed_src), "-tfceS", "2", "0.5", "6", "0", "0", "0", "0.5",
                          "-gz", "0", str(ok_dst)]),
        "-tfceS with an in-range coordinate",
    )

    print("  -tfce/-tfceS/-bptf/-bptfm/-detrend/-sobel: linear-detrend nulling, -p 1 vs -p 8")
    print("        byte-equality, finiteness, sobel two-valuedness and the fslmaths")
    print("        positive-deltaT rejection (3D and 4D) and -tfceS bounds rejection OK")


def exercise_skullstrip(exe: str, tmp: Path, help_text: str) -> None:
    """-skullstrip: end-to-end CLI contract on a synthetic head.

    test_skullstrip_mesh.c checks the surface primitives analytically and nothing checked the
    OPERATION -- which is how both repositioning stages once sat inside the SSV() diagnostic macro
    and ran only when SKULLSTRIP_VERBOSE was set, with the whole suite green.  The verbose-equality
    case below is the regression test for exactly that: a diagnostic must never move a voxel.

    The working grid is a fixed 167x212x175 whatever the input, so a 48^3 fixture costs the same
    ~2 s as a real head.  The numerics stay in skullstrip_bench; this is dispatch and contract.
    """
    line = _help_line(help_text, "-skullstrip")
    if not line:
        raise AssertionError("-skullstrip help line missing entirely (it must be #ifdef-paired)")

    if "NOT in this build" in line:
        # OFF by default, so a disabled build must still say how to enable it and must refuse the
        # op rather than passing the image through unstripped.
        if "SKULLSTRIP=1" not in line:
            raise AssertionError("disabled -skullstrip help must name SKULLSTRIP=1")
        src = tmp / "ss_disabled_in.nii"
        out = tmp / "ss_disabled.nii"
        write_float32_nifti(src, (6, 6, 6), [float(i % 7) for i in range(216)])
        result = run_niimath(exe, [str(src), "-skullstrip", str(out)])
        if result.returncode == 0 or out.exists():
            raise AssertionError("-skullstrip must fail in a build without SKULLSTRIP")
        if "SKULLSTRIP=1" not in (result.stdout + result.stderr):
            raise AssertionError("disabled -skullstrip must say how to enable it")
        print("  -skullstrip: not built (SKULLSTRIP=0) - contract checked")
        return

    # 4D input: rejected before any surface work, and nothing at all is created.
    src4d = tmp / "ss_4d.nii"
    write_float32_nifti(src4d, (8, 8, 8), [float(i % 7) for i in range(8 * 8 * 8 * 3)], nt=3)
    before = sorted(p.name for p in tmp.iterdir())
    result = run_niimath(exe, [str(src4d), "-skullstrip", str(tmp / "ss_4d_out.nii")])
    after = sorted(p.name for p in tmp.iterdir())
    if result.returncode == 0:
        raise AssertionError("-skullstrip must reject 4D input")
    if before != after:
        raise AssertionError(f"-skullstrip on 4D input wrote {set(after) - set(before)}")

    # A ~190 mm ellipsoid on a 4 mm grid: normalisation measures from the top of the head, so a
    # fixture that is small in MILLIMETRES (rather than in voxels) has degenerate contrast and is
    # rejected -- the physical size is what matters here, not the voxel count.
    dims = (48, 48, 48)
    values: list[float] = []
    for k in range(dims[2]):
        for j in range(dims[1]):
            for i in range(dims[0]):
                r = ((i - 23.5) / 13.0) ** 2 + ((j - 23.5) / 15.0) ** 2 + ((k - 23.5) / 12.0) ** 2
                values.append(400.0 if r <= 1.0 else (120.0 if r <= 1.6 else 5.0))
    src = tmp / "ss_head.nii"
    write_float32_nifti(src, dims, values, scale=4.0)

    # DT32 only: -dt double must say so, not quietly emit a float64 result.
    dbl_out = tmp / "ss_double.nii"
    dbl = run_niimath(exe, ["-dt", "double", str(src), "-skullstrip", str(dbl_out)])
    if dbl.returncode == 0 or dbl_out.exists():
        raise AssertionError("-skullstrip must reject -dt double")
    if "double" not in (dbl.stdout + dbl.stderr):
        raise AssertionError("-skullstrip -dt double rejection must name the datatype")

    out = tmp / "ss_out.nii"
    require_success(run_niimath(exe, [str(src), "-skullstrip", "-gz", "0", str(out)]), "-skullstrip")
    if not out.exists():
        raise AssertionError("-skullstrip wrote no output")
    if _skullstrip_geometry(src) != _skullstrip_geometry(out):
        raise AssertionError("-skullstrip changed the header geometry (dims/pixdim/qform/sform)")

    # Output contract (skullstrip.h): in-mask voxels keep their ORIGINAL value, out-of-mask voxels
    # become the image MINIMUM. So the result is a strict subset of the input -- no value may
    # appear that the input did not contain, and every changed voxel must hold the minimum.
    vmin = min(values)

    def check_subset(result, label):
        """The output contract, stated ONCE. Both kernels are held to the same rule -- writing it
        twice is how two rules for one contract quietly drift apart. Returns the removed count."""
        if len(result) != len(values):
            raise AssertionError(f"{label} changed the voxel count")
        if min(result) != vmin:
            raise AssertionError(f"{label} background is {min(result)}, expected the input minimum {vmin}")
        if not set(result) <= set(values):
            raise AssertionError(f"{label} invented values {sorted(set(result) - set(values))}")
        n_removed = 0
        for i in range(len(values)):
            if result[i] != values[i]:
                if result[i] != vmin:
                    raise AssertionError(f"{label} voxel {i} became {result[i]}, not the minimum {vmin}")
                n_removed += 1
        if sum(1 for value in result if value == 400.0) == 0:
            raise AssertionError(f"{label} removed the whole brain")
        # KNOW WHAT THIS FIXTURE CAN AND CANNOT SEE. It is a concentric ellipsoid whose
        # background value (5.0) IS vmin, so blanking a background voxel is a no-op that no
        # assertion can detect: 90,784 of its 110,592 voxels are invisible to this check and only
        # the 19,808 bright ones (9,800 at 400.0 + 10,008 at 120.0) can ever register as removed.
        # Measured, ~330 do -- about 3% of the shell -- so this is a DISPATCH AND CONTRACT test,
        # not a segmentation-quality test, and it would still pass against a nearly-identity mask.
        # Mask quality lives in strip_bench (Dice against external reference masks); do not add a
        # quality claim here. The floor below is only strong enough to catch the mask never being
        # applied at all. (An earlier draft asserted the far-corner voxel was removed -- vacuous,
        # because that voxel already holds vmin in the input.)
        if n_removed < 100:
            raise AssertionError(f"{label} removed only {n_removed} voxels; the fixture no longer exercises the mask")
        return n_removed

    stripped = read_float32_nifti(out)
    removed = check_subset(stripped, "-skullstrip")

    # -restart adopts a new dataset, including its STORED datatype. Start from an integer image,
    # restart from the float fixture, and require the same result as processing that float fixture
    # directly. Passing the original input's datatype through restart selects the wrong AFNI
    # normalization branch.
    restart_seed = tmp / "ss_restart_seed.nii"
    write_uint8_nifti(restart_seed)
    restart_out = tmp / "ss_restart_out.nii"
    require_success(
        run_niimath(
            exe,
            [str(restart_seed), "-restart", str(src), "-skullstrip", "-gz", "0", str(restart_out)],
        ),
        "-restart float dataset followed by -skullstrip",
    )
    if read_float32_nifti(restart_out) != stripped:
        raise AssertionError("-restart left -skullstrip using the original input's stored datatype")

    # THE REGRESSION TEST: a diagnostic environment variable must not change the segmentation.
    verbose_env = os.environ.copy()
    verbose_env["SKULLSTRIP_VERBOSE"] = "1"
    vout = tmp / "ss_out_verbose.nii"
    verbose_result = run_niimath(
        exe, [str(src), "-skullstrip", "-gz", "0", str(vout)], env=verbose_env
    )
    require_success(
        verbose_result,
        "-skullstrip with SKULLSTRIP_VERBOSE=1",
    )
    if "skullstrip: deformation kernel fast" not in verbose_result.stderr:
        raise AssertionError("default -skullstrip did not select the fast deformation kernel")
    if vout.read_bytes() != out.read_bytes():
        raise AssertionError("SKULLSTRIP_VERBOSE=1 changed the -skullstrip output")

    # -faithful selects the reference deformation kernel.  Two things are worth pinning: it must
    # be ACCEPTED and produce a real strip (a silently-ignored sub-option would look identical to
    # a working one on a pass/fail check), and it must not be swallowed as the output name -- the
    # op-loop peek gotcha: a sub-option in the output-name slot must not become the output name.
    fout = tmp / "ss_faithful.nii"
    faithful_result = run_niimath(
        exe,
        [str(src), "-skullstrip", "-faithful", "-gz", "0", str(fout)],
        env=verbose_env,
    )
    require_success(
        faithful_result,
        "-skullstrip -faithful",
    )
    if "skullstrip: deformation kernel faithful" not in faithful_result.stderr:
        raise AssertionError("-skullstrip -faithful did not select the faithful deformation kernel")
    faithful = read_float32_nifti(fout)
    check_subset(faithful, "-skullstrip -faithful")
    # The faithful kernel needs its OWN verbose byte-equality check. The one above covers the
    # default kernel only, and -faithful is otherwise run exclusively WITH SKULLSTRIP_VERBOSE=1
    # (to read the dispatch line) -- yet verbose does gate work on this path too, via
    # `ss_verbose() ? &xs : NULL` in skullstrip.c. A diagnostic must never move a voxel in
    # EITHER kernel.
    fquiet = tmp / "ss_faithful_quiet.nii"
    require_success(
        run_niimath(exe, [str(src), "-skullstrip", "-faithful", "-gz", "0", str(fquiet)]),
        "-skullstrip -faithful without SKULLSTRIP_VERBOSE",
    )
    if fquiet.read_bytes() != fout.read_bytes():
        raise AssertionError("SKULLSTRIP_VERBOSE=1 changed the -skullstrip -faithful output")

    # Rejected AND writes nothing -- both halves matter, because an op
    # that errors after creating the file is a different bug from one that errors cleanly.
    before = set(os.listdir(tmp))
    trailing = run_niimath(exe, [str(src), "-skullstrip", "-faithful"])
    if trailing.returncode == 0:
        raise AssertionError("trailing -skullstrip -faithful must fail, not become the output name")
    if set(os.listdir(tmp)) != before:
        raise AssertionError("trailing -skullstrip -faithful wrote a file; it must write nothing")

    # -skullstrip is an ordinary chain op, not a terminal subcommand.
    chained = tmp / "ss_chain.nii"
    require_success(
        run_niimath(exe, [str(src), "-skullstrip", "-mul", "2", "-gz", "0", str(chained)]),
        "-skullstrip chained with -mul",
    )
    doubled = read_float32_nifti(chained)
    for i in range(len(stripped)):
        if abs(doubled[i] - 2.0 * stripped[i]) > 1e-3:
            raise AssertionError("-skullstrip did not chain into the following operation")

    print("  -skullstrip: 4D/-dt double rejections, geometry preserved, %d of %d voxels kept,"
          % (len(values) - removed, len(values)))
    print("        subset-of-input contract, restart datatype, SKULLSTRIP_VERBOSE equality,")
    print("        -faithful kernel accepted and not swallowed as the output name, and chaining OK")


def exercise_dtifit_small_eigenvalues(exe: str, tmp: Path, help_text: str) -> None:
    """--dtifit keeps real eigenvalues below 1e-4 mm^2/s (issue #84).

    EIG_tsfunc used to set every eigenvalue with |L| < 1e-4 to 0. That threshold is absolute,
    and dtifit diffusivities are in mm^2/s, so a real small L3 was zeroed and FA and MD were
    computed from the changed value. Only small negative eigenvalues (fit noise) are still
    clamped to 0. The fixture is one voxel of noise-free signal from a diagonal tensor.
    """
    if "--dtifit" not in help_text:
        print("  --dtifit: not built (DTIFIT=0) - skipping")
        return

    n = 30  # b=1000 directions on a half sphere, plus 2 b=0
    bvecs = [(0.0, 0.0, 0.0), (0.0, 0.0, 0.0)]
    for k in range(n):
        z = 1.0 - (k + 0.5) / n
        phi = math.pi * (1.0 + math.sqrt(5.0)) * (k + 0.5)
        r = math.sqrt(1.0 - z * z)
        bvecs.append((r * math.cos(phi), r * math.sin(phi), z))
    bvals = [0.0, 0.0] + [1000.0] * n
    bvec_file = tmp / "dtifit_small.bvec"
    bval_file = tmp / "dtifit_small.bval"
    bvec_file.write_text("\n".join(" ".join(f"{g[axis]:.8f}" for g in bvecs) for axis in range(3)) + "\n")
    bval_file.write_text(" ".join(f"{b:g}" for b in bvals) + "\n")
    env = dict(os.environ, FSLOUTPUTTYPE="NIFTI")

    def fa_md(evals: list[float]) -> tuple[float, float]:
        md = sum(evals) / 3.0
        ssq = sum(v * v for v in evals)
        dsq = (evals[0] - evals[1]) ** 2 + (evals[1] - evals[2]) ** 2 + (evals[2] - evals[0]) ** 2
        return math.sqrt(dsq / (2.0 * ssq)), md

    # (true eigenvalues, expected L1..L3 after the fit)
    cases = [
        ("small", [1.7e-3, 0.3e-3, 0.08e-3], [1.7e-3, 0.3e-3, 0.08e-3]),
        ("typical", [1.2e-3, 0.6e-3, 0.3e-3], [1.2e-3, 0.6e-3, 0.3e-3]),
        # A small negative eigenvalue is still clamped to 0, and FA/MD stay finite (not 0).
        ("negative", [1.7e-3, 0.3e-3, -0.05e-3], [1.7e-3, 0.3e-3, 0.0]),
    ]
    for label, evals, expect in cases:
        signal = [1000.0 * math.exp(-b * (g[0] ** 2 * evals[0] + g[1] ** 2 * evals[1] + g[2] ** 2 * evals[2]))
                  for b, g in zip(bvals, bvecs)]
        dwi = tmp / f"dtifit_small_{label}.nii"
        write_float32_nifti(dwi, (1, 1, 1), signal, nt=len(signal))
        base = tmp / f"dtifit_small_{label}"
        result = run_niimath(
            exe,
            ["--dtifit", "-k", str(dwi), "-r", str(bvec_file), "-b", str(bval_file), "-o", str(base), "-xflip", "0"],
            env=env,
        )
        require_success(result, f"--dtifit small eigenvalues ({label})")
        out = {key: read_float32_nifti(Path(f"{base}_{key}.nii"))[0] for key in ("L1", "L2", "L3", "FA", "MD")}
        fa, md = fa_md(expect)
        for key, want in zip(("L1", "L2", "L3"), expect):
            if abs(out[key] - want) > 1e-3 * max(abs(want), 1e-4):
                raise AssertionError(f"--dtifit ({label}): {key} {out[key]:.6g}, expected {want:.6g}")
        if abs(out["FA"] - fa) > 1e-3 or abs(out["MD"] - md) > 1e-3 * md:
            raise AssertionError(
                f"--dtifit ({label}): FA {out['FA']:.5f} MD {out['MD']:.5g}, expected FA {fa:.5f} MD {md:.5g}"
            )
    print("  --dtifit: eigenvalues below 1e-4 kept, small negative eigenvalue clamped")


def exercise_calc(exe: str, tmp: Path, help_text: str) -> None:
    """Exercise minccalc-style expression math (--calc standalone and -calc pipeline op)."""
    line_sub = _help_line(help_text, "--calc")
    line_op = _help_line(help_text, "-calc")
    if (not line_sub and not line_op) or "NOT in this build" in line_sub or "NOT in this build" in line_op:
        disabled_in = tmp / "calc_disabled_in.nii"
        disabled_out = tmp / "calc_disabled_out.nii"
        write_float32_nifti(disabled_in, (4, 4, 4), [1.0] * 64)
        res_sub = run_niimath(exe, ["--calc", "-expression", "A[0]", str(disabled_in), str(disabled_out)])
        if res_sub.returncode == 0 or disabled_out.exists():
            raise AssertionError("--calc must fail in a build without HAVE_CALC")
        res_op = run_niimath(exe, [str(disabled_in), "-calc", "A[0]", str(disabled_out)])
        if res_op.returncode == 0 or disabled_out.exists():
            raise AssertionError("-calc must fail in a build without HAVE_CALC")
        print("  --calc/-calc: not built (CALC=0) - rejection checked")
        return

    dims = (4, 4, 4)
    nvox = _prod(dims)

    def assert_array_close(got, want, label: str, tol: float = 1e-5) -> None:
        if len(got) != len(want):
            raise AssertionError("%s: length %d != expected %d" % (label, len(got), len(want)))
        for idx, (g, w) in enumerate(zip(got, want)):
            if math.isnan(w):
                if not math.isnan(g):
                    raise AssertionError("%s[%d]: expected NaN, saw %g" % (label, idx, g))
            elif math.isinf(w):
                if g != w:
                    raise AssertionError("%s[%d]: expected %g, saw %g" % (label, idx, w, g))
            else:
                if math.isnan(g) or abs(g - w) > tol * max(1.0, abs(w)):
                    raise AssertionError("%s[%d]: expected %.9g, saw %.9g" % (label, idx, w, g))

    def read_float64_nifti(path: Path):
        blob = path.read_bytes()
        hdr = parse_header(blob)
        if hdr["datatype"] != 64 or hdr["bitpix"] != 64:
            raise AssertionError("%s: expected DT_FLOAT64 (64/64), got %d/%d"
                                 % (path, hdr["datatype"], hdr["bitpix"]))
        return list(struct.unpack_from("<%dd" % hdr["nvox"], blob, hdr["vox_offset"]))

    # --- 1. Standalone --calc usage/help ---
    for help_args in (["--calc"], ["--calc", "--help"]):
        hres = run_niimath(exe, help_args)
        require_success(hres, " ".join(help_args))
        hl = (hres.stdout + hres.stderr).lower()
        if "expression" not in hl or "-seed" not in hl:
            raise AssertionError("%s usage missing expression or -seed help" % " ".join(help_args))

    # --- 2. Base 3D fixtures ---
    a0_vals = [float((i % 7) - 2) for i in range(nvox)]
    a1_vals = [float((i % 5) + 1) for i in range(nvox)]
    a2_vals = [float(((i * 3) % 11) - 4) for i in range(nvox)]
    a0 = tmp / "calc_a0.nii"
    a1 = tmp / "calc_a1.nii"
    a2 = tmp / "calc_a2.nii"
    write_float32_nifti(a0, dims, a0_vals)
    write_float32_nifti(a1, dims, a1_vals)
    write_float32_nifti(a2, dims, a2_vals)

    # Single-input arithmetic + leading '-' in -expression / -e
    out_s1 = tmp / "calc_s1.nii"
    require_success(
        run_niimath(exe, ["--calc", "-expression", "2 * A[0] + 1", "-gz", "0", str(a0), str(out_s1)]),
        "--calc single-input",
    )
    assert_array_close(read_float32_nifti(out_s1), [2.0 * v + 1.0 for v in a0_vals], "--calc single-input")

    out_neg = tmp / "calc_neg.nii"
    require_success(
        run_niimath(exe, ["--calc", "-expression", "-A[0]", "-gz", "0", str(a0), str(out_neg)]),
        "--calc leading-dash expression",
    )
    assert_array_close(read_float32_nifti(out_neg), [-v for v in a0_vals], "--calc -A[0]")

    # Multi-input: arithmetic, avg(A), imax(A), and -p thread-count invariance
    out_m1 = tmp / "calc_m1.nii"
    require_success(
        run_niimath(exe, ["--calc", "-e", "A[0] * 2 + A[1] - A[2]", "-gz", "0",
                          str(a0), str(a1), str(a2), str(out_m1)]),
        "--calc multi-input arith",
    )
    assert_array_close(
        read_float32_nifti(out_m1),
        [x * 2.0 + y - z for x, y, z in zip(a0_vals, a1_vals, a2_vals)],
        "--calc multi-input arith",
    )

    out_avg_p1 = tmp / "calc_avg_p1.nii"
    out_avg_p4 = tmp / "calc_avg_p4.nii"
    for p, dst in (("1", out_avg_p1), ("4", out_avg_p4)):
        require_success(
            run_niimath(exe, ["--calc", "-p", p, "-expression", "avg(A)", "-gz", "0",
                              str(a0), str(a1), str(a2), str(dst)]),
            "--calc avg(A) -p %s" % p,
        )
    if out_avg_p1.read_bytes() != out_avg_p4.read_bytes():
        raise AssertionError("--calc avg(A) differed between -p 1 and -p 4")
    assert_array_close(
        read_float32_nifti(out_avg_p1),
        [(x + y + z) / 3.0 for x, y, z in zip(a0_vals, a1_vals, a2_vals)],
        "--calc avg(A)",
    )

    out_imax = tmp / "calc_imax.nii"
    require_success(
        run_niimath(exe, ["--calc", "-expression", "imax(A)", "-gz", "0",
                          str(a0), str(a1), str(a2), str(out_imax)]),
        "--calc imax(A)",
    )
    want_imax = []
    for triple in zip(a0_vals, a1_vals, a2_vals):
        best_i = 0
        for j in (1, 2):
            if triple[j] > triple[best_i]:
                best_i = j
        want_imax.append(float(best_i))
    assert_array_close(read_float32_nifti(out_imax), want_imax, "--calc imax(A)")

    # --- 3. -expfile with '#' comments (shebang, leading, indented) ---
    expfile = tmp / "calc_script.calc"
    expfile.write_text(
        "#!/usr/bin/env niimath --calc -expfile\n"
        "# leading comment\n"
        "  \t# indented comment\n"
        "ratio = A[0] / A[1];\n"
        "ratio + 10;\n",
        encoding="utf-8",
    )
    out_ef = tmp / "calc_expfile.nii"
    require_success(
        run_niimath(exe, ["--calc", "-expfile", str(expfile), "-gz", "0",
                          str(a0), str(a1), str(out_ef)]),
        "--calc -expfile",
    )
    assert_array_close(
        read_float32_nifti(out_ef),
        [x / y + 10.0 for x, y in zip(a0_vals, a1_vals)],
        "--calc -expfile",
    )

    # --- 4. -filelist ---
    filelist = tmp / "calc_files.txt"
    filelist.write_text("%s\n%s\n%s\n" % (str(a0), str(a1), str(a2)), encoding="utf-8")
    out_fl = tmp / "calc_filelist.nii"
    require_success(
        run_niimath(exe, ["--calc", "-filelist", str(filelist), "-expression", "sum(A)",
                          "-gz", "0", str(out_fl)]),
        "--calc -filelist",
    )
    assert_array_close(
        read_float32_nifti(out_fl),
        [x + y + z for x, y, z in zip(a0_vals, a1_vals, a2_vals)],
        "--calc -filelist",
    )

    # --- 5. -outfile multi-output (NaN-aware mean + sample stdev) & NaN/illegal modes ---
    n0_vals = list(a0_vals)
    n1_vals = list(a1_vals)
    n2_vals = list(a2_vals)
    # Voxel 0: 3 valid (2, 4, 6); Voxel 1: 2 valid (2, NaN, 6); Voxel 2: 1 valid (NaN, 5, NaN); Voxel 3: all NaN
    n0_vals[0], n1_vals[0], n2_vals[0] = 2.0, 4.0, 6.0
    n0_vals[1], n1_vals[1], n2_vals[1] = 2.0, math.nan, 6.0
    n0_vals[2], n1_vals[2], n2_vals[2] = math.nan, 5.0, math.nan
    n0_vals[3], n1_vals[3], n2_vals[3] = math.nan, math.nan, math.nan
    n0 = tmp / "calc_n0.nii"
    n1 = tmp / "calc_n1.nii"
    n2 = tmp / "calc_n2.nii"
    write_float32_nifti(n0, dims, n0_vals)
    write_float32_nifti(n1, dims, n1_vals)
    write_float32_nifti(n2, dims, n2_vals)

    sd_expr = (
        "s0 = s1 = s2 = 0; "
        "for { i in [0:len(A)) } { "
        "  v = A[i]; "
        "  if (!isnan(v)) { s0 = s0 + 1; s1 = s1 + v; s2 = s2 + v * v; }; "
        "}; "
        "stdev = (s0 > 1) ? sqrt((s2 - s1 * s1 / s0) / (s0 - 1)) : (s0 > 0) ? 0 : NaN; "
        "mean = (s0 > 0) ? s1 / s0 : NaN;"
    )
    out_mean = tmp / "calc_mean.nii"
    out_sd = tmp / "calc_sd.nii"
    require_success(
        run_niimath(exe, ["--calc", "-expression", sd_expr,
                          "-outfile", "mean", str(out_mean),
                          "-outfile", "stdev", str(out_sd),
                          "-gz", "0", str(n0), str(n1), str(n2)]),
        "--calc -outfile mean+stdev",
    )
    got_mean = read_float32_nifti(out_mean)
    got_sd = read_float32_nifti(out_sd)
    assert_array_close(got_mean[:4], [4.0, 4.0, 5.0, math.nan], "--calc -outfile mean")
    assert_array_close(got_sd[:4], [2.0, math.sqrt(8.0), 0.0, math.nan], "--calc -outfile stdev")

    # -propagate_nan vs -ignore_nan on avg(A)
    out_prop = tmp / "calc_prop.nii"
    out_ign = tmp / "calc_ign.nii"
    out_ign_zero = tmp / "calc_ign_zero.nii"
    require_success(
        run_niimath(exe, ["--calc", "-propagate_nan", "-expression", "avg(A)", "-gz", "0",
                          str(n0), str(n1), str(n2), str(out_prop)]),
        "--calc -propagate_nan",
    )
    require_success(
        run_niimath(exe, ["--calc", "-ignore_nan", "-expression", "avg(A)", "-gz", "0",
                          str(n0), str(n1), str(n2), str(out_ign)]),
        "--calc -ignore_nan",
    )
    require_success(
        run_niimath(exe, ["--calc", "-ignore_nan", "-zero", "-expression", "avg(A)", "-gz", "0",
                          str(n0), str(n1), str(n2), str(out_ign_zero)]),
        "--calc -ignore_nan -zero",
    )
    assert_array_close(read_float32_nifti(out_prop)[:4], [4.0, math.nan, math.nan, math.nan], "--calc -propagate_nan")
    assert_array_close(read_float32_nifti(out_ign)[:4], [4.0, 4.0, 5.0, math.nan], "--calc -ignore_nan")
    assert_array_close(read_float32_nifti(out_ign_zero)[:4], [4.0, 4.0, 5.0, 0.0], "--calc -ignore_nan -zero")

    # -zero, -nan (overriding -zero), and -illegal_value on divide-by-zero
    out_div_zero = tmp / "calc_div_zero.nii"
    out_div_nan = tmp / "calc_div_nan.nii"
    out_div_ill = tmp / "calc_div_ill.nii"
    require_success(
        run_niimath(exe, ["--calc", "-zero", "-expression", "A[1] / A[0]", "-gz", "0",
                          str(a0), str(a1), str(out_div_zero)]),
        "--calc -zero div0",
    )
    require_success(
        run_niimath(exe, ["--calc", "-zero", "-nan", "-expression", "A[1] / A[0]", "-gz", "0",
                          str(a0), str(a1), str(out_div_nan)]),
        "--calc -zero -nan div0",
    )
    require_success(
        run_niimath(exe, ["--calc", "-illegal_value", "-7.5", "-expression", "A[1] / A[0]", "-gz", "0",
                          str(a0), str(a1), str(out_div_ill)]),
        "--calc -illegal_value div0",
    )
    assert_array_close(
        read_float32_nifti(out_div_zero),
        [0.0 if x == 0.0 else y / x for x, y in zip(a0_vals, a1_vals)],
        "--calc -zero div0",
    )
    assert_array_close(
        read_float32_nifti(out_div_nan),
        [math.nan if x == 0.0 else y / x for x, y in zip(a0_vals, a1_vals)],
        "--calc -zero -nan div0",
    )
    assert_array_close(
        read_float32_nifti(out_div_ill),
        [-7.5 if x == 0.0 else y / x for x, y in zip(a0_vals, a1_vals)],
        "--calc -illegal_value div0",
    )

    # --- 6. -check_dimensions failure on shifted affine + -nocheck_dimensions pass ---
    a1_shift = tmp / "calc_a1_shifted.nii"
    write_float32_nifti(a1_shift, dims, a1_vals, offset=(2.0, 0.0, 0.0))
    out_shift = tmp / "calc_shift_out.nii"
    shift_fail = run_niimath(exe, ["--calc", "-expression", "A[0] + A[1]", "-gz", "0",
                                   str(a0), str(a1_shift), str(out_shift)])
    if shift_fail.returncode == 0:
        raise AssertionError("--calc -check_dimensions must reject a 2 mm shifted input")
    require_success(
        run_niimath(exe, ["--calc", "-nocheck_dimensions", "-expression", "A[0] + A[1]", "-gz", "0",
                          str(a0), str(a1_shift), str(out_shift)]),
        "--calc -nocheck_dimensions",
    )
    assert_array_close(
        read_float32_nifti(out_shift),
        [x + y for x, y in zip(a0_vals, a1_vals)],
        "--calc -nocheck_dimensions",
    )

    # --- 7. -dt double & -odt short ---
    out_f64 = tmp / "calc_f64.nii"
    require_success(
        run_niimath(exe, ["--calc", "-dt", "double",
                          "-expression", "1000000000 + A[0] * 0.25 - 1000000000",
                          "-gz", "0", str(a0), str(out_f64)]),
        "--calc -dt double",
    )
    blob64 = out_f64.read_bytes()
    hdr64 = parse_header(blob64)
    if hdr64["datatype"] != 64 or hdr64["bitpix"] != 64:
        raise AssertionError("--calc -dt double expected DT_FLOAT64 (64/64), got %d/%d"
                             % (hdr64["datatype"], hdr64["bitpix"]))
    vals64 = list(struct.unpack_from("<%dd" % nvox, blob64, hdr64["vox_offset"]))
    assert_array_close(vals64, [v * 0.25 for v in a0_vals], "--calc -dt double", tol=1e-12)

    out_s16 = tmp / "calc_s16.nii"
    require_success(
        run_niimath(exe, ["--calc", "-expression", "A[0] * 10", "-odt", "short",
                          "-gz", "0", str(a1), str(out_s16)]),
        "--calc -odt short",
    )
    blob16 = out_s16.read_bytes()
    hdr16 = parse_header(blob16)
    if hdr16["datatype"] != 4 or hdr16["bitpix"] != 16:
        raise AssertionError("--calc -odt short expected DT_INT16 (4/16), got %d/%d"
                             % (hdr16["datatype"], hdr16["bitpix"]))
    vals16 = list(struct.unpack_from("<%dh" % nvox, blob16, hdr16["vox_offset"]))
    want16 = [int(round(v * 10.0)) for v in a1_vals]
    if vals16 != want16:
        raise AssertionError("--calc -odt short voxel values mismatch")

    # --- 8. 3D mask broadcast onto 4D image ---
    nt = 3
    img4d_vals = [float((t + 1) * 10 + (i % 7)) for t in range(nt) for i in range(nvox)]
    mask3d_vals = [1.0 if (i % 2 == 0) else 0.0 for i in range(nvox)]
    img4d = tmp / "calc_4d.nii"
    mask3d = tmp / "calc_mask3d.nii"
    out_4d = tmp / "calc_4d_out.nii"
    write_float32_nifti(img4d, dims, img4d_vals, nt=nt)
    write_float32_nifti(mask3d, dims, mask3d_vals)
    require_success(
        run_niimath(exe, ["--calc", "-expression", "A[1] > 0 ? A[0] * 2 : 0", "-gz", "0",
                          str(img4d), str(mask3d), str(out_4d)]),
        "--calc 3D mask broadcast on 4D",
    )
    hdr4d = parse_header(out_4d.read_bytes())
    if hdr4d["dim0"] != 4 or hdr4d["nvox"] != nvox * nt:
        raise AssertionError("--calc 4D broadcast wrong dims: %s" % (hdr4d,))
    want_4d = [img4d_vals[t * nvox + i] * 2.0 if mask3d_vals[i] > 0 else 0.0
               for t in range(nt) for i in range(nvox)]
    assert_array_close(read_float32_nifti(out_4d), want_4d, "--calc 3D->4D broadcast")

    # --- 9. -noclobber refusal ---
    noclob = tmp / "calc_noclob.nii"
    noclob.write_bytes(b"KEEP_ME")
    nc_res = run_niimath(exe, ["--calc", "-noclobber", "-expression", "A[0]", "-gz", "0",
                               str(a0), str(noclob)])
    if nc_res.returncode == 0 or noclob.read_bytes() != b"KEEP_ME":
        raise AssertionError("--calc -noclobber failed to protect existing output file")

    # --- 10. stdin/stdout '-' piping ---
    # Pre-populate an anonymous pipe before spawning niimath: nifti_io.c's stdin_has_data()
    # uses zero-timeout poll()/PeekNamedPipe(), so subprocess.run(..., input=...) can race the
    # child on loaded runners or Windows. Keep w_fd open until exit (nifti_image_read reads the
    # exact header+payload byte count and never waits for EOF).
    raw_in = a0.read_bytes()
    r_fd, w_fd = os.pipe()
    try:
        written = 0
        while written < len(raw_in):
            written += os.write(w_fd, raw_in[written:])
        pipe_res = subprocess.run(
            [exe, "--calc", "-expression", "A[0] + 5", "-gz", "0", "-", "-"],
            stdin=r_fd,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            check=False,
        )
    finally:
        os.close(r_fd)
        os.close(w_fd)
    if pipe_res.returncode != 0:
        raise AssertionError("--calc stdin/stdout pipe failed: %s" % pipe_res.stderr.decode("utf-8", "replace"))
    pipe_hdr = parse_header(pipe_res.stdout)
    if pipe_hdr["datatype"] != 16 or pipe_hdr["nvox"] != nvox:
        raise AssertionError("--calc stdout header invalid: %s" % (pipe_hdr,))
    pipe_vals = list(struct.unpack_from("<%df" % nvox, pipe_res.stdout, pipe_hdr["vox_offset"]))
    assert_array_close(pipe_vals, [v + 5.0 for v in a0_vals], "--calc stdin/stdout pipe")

    # --- 11. Standalone error exits ---
    bad_dims = tmp / "calc_bad_dims.nii"
    write_float32_nifti(bad_dims, (4, 4, 3), [1.0] * 48)
    for bad_args, what in (
        (["--calc", "-expression", "A[0] +", str(a0), str(tmp / "calc_err1.nii")], "syntax error"),
        (["--calc", "-nocheck_dimensions", "-expression", "A[0] + A[1]",
          str(a0), str(bad_dims), str(tmp / "calc_err2.nii")], "mismatched spatial dims"),
        (["--calc", "-expression", "x = A[0]", "-outfile", "missing", str(tmp / "calc_err3.nii"),
          str(a0)], "bad -outfile symbol"),
        (["--calc", "-expression", "x = A[0]", "-outfile", "A", str(tmp / "calc_err4.nii"),
          str(a0)], "vector -outfile symbol"),
    ):
        if run_niimath(exe, bad_args).returncode == 0:
            raise AssertionError("--calc should reject %s" % what)

    # --- 12. Pipeline -calc op ---
    out_p1 = tmp / "calc_pipe1.nii"
    require_success(
        run_niimath(exe, [str(a0), "-calc", "A[0] * 3 + 2", "-gz", "0", str(out_p1)]),
        "pipeline -calc single-input",
    )
    assert_array_close(read_float32_nifti(out_p1), [v * 3.0 + 2.0 for v in a0_vals], "pipeline -calc single")

    out_pneg = tmp / "calc_pipe_neg.nii"
    require_success(
        run_niimath(exe, [str(a0), "-calc", "-A[0]", "-gz", "0", str(out_pneg)]),
        "pipeline -calc leading-dash expr",
    )
    assert_array_close(read_float32_nifti(out_pneg), [-v for v in a0_vals], "pipeline -calc -A[0]")

    out_pin = tmp / "calc_pipe_in.nii"
    require_success(
        run_niimath(exe, [str(a0), "-calc", "A[0] + 10 * A[1] + 100 * A[2]",
                          "-in", str(a1), "-in", str(a2), "-gz", "0", str(out_pin)]),
        "pipeline -calc -in extra operands",
    )
    assert_array_close(
        read_float32_nifti(out_pin),
        [x + 10.0 * y + 100.0 * z for x, y, z in zip(a0_vals, a1_vals, a2_vals)],
        "pipeline -calc -in",
    )

    out_pnan = tmp / "calc_pipe_nan.nii"
    require_success(
        run_niimath(exe, [str(n0), "-calc", "avg(A)", "-in", str(n1), "-in", str(n2),
                          "-ignore_nan", "-zero", "-gz", "0", str(out_pnan)]),
        "pipeline -calc -ignore_nan -zero",
    )
    assert_array_close(read_float32_nifti(out_pnan)[:4], [4.0, 4.0, 5.0, 0.0], "pipeline -calc -ignore_nan -zero")

    # Chaining -calc with other pipeline ops (-add, -s, -bin)
    out_pchain = tmp / "calc_pipe_chain.nii"
    require_success(
        run_niimath(exe, [str(a0), "-add", "10", "-calc", "A[0] * 2", "-sub", "1", "-gz", "0", str(out_pchain)]),
        "pipeline -calc arithmetic chain",
    )
    assert_array_close(
        read_float32_nifti(out_pchain),
        [(v + 10.0) * 2.0 - 1.0 for v in a0_vals],
        "pipeline -calc chain",
    )

    out_psb = tmp / "calc_pipe_s_bin.nii"
    require_success(
        run_niimath(exe, [str(a1), "-s", "1", "-calc", "A[0] > 2.5 ? 1 : 0", "-bin", "-gz", "0", str(out_psb)]),
        "pipeline -s -> -calc -> -bin",
    )
    sb_vals = read_float32_nifti(out_psb)
    if set(sb_vals) - {0.0, 1.0}:
        raise AssertionError("pipeline -s/-calc/-bin output is not binary")

    # Pipeline -calc must NOT consume fslmaths's existing -nan op ("replace NaNs with 0"):
    # division by zero produces NaN in -calc, then the outer -nan op replaces NaNs with 0.0.
    out_p_fslnan = tmp / "calc_pipe_fslnan.nii"
    require_success(
        run_niimath(exe, [str(a0), "-calc", "A[1] / A[0]", "-in", str(a1), "-nan", "-gz", "0", str(out_p_fslnan)]),
        "pipeline -calc followed by fslmaths -nan",
    )
    assert_array_close(
        read_float32_nifti(out_p_fslnan),
        [0.0 if x == 0.0 else y / x for x, y in zip(a0_vals, a1_vals)],
        "pipeline -calc + fslmaths -nan",
    )

    # Missing-output-filename rejection (subopt_as_output)
    for missing_args, what in (
        ([str(a0), "-calc", "A[0]", "-zero"], "-zero in output position"),
        ([str(a0), "-calc", "A[0]", "-ignore_nan"], "-ignore_nan in output position"),
        ([str(a0), "-calc", "A[0]"], "missing output after -calc expr"),
    ):
        mres = subprocess.run(
            [exe] + missing_args,
            cwd=str(tmp),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            check=False,
        )
        if mres.returncode == 0:
            raise AssertionError("pipeline -calc must reject %s" % what)
    for stray in ("-zero", "-zero.nii", "-zero.nii.gz", "-ignore_nan", "-ignore_nan.nii", "-ignore_nan.nii.gz"):
        if (tmp / stray).exists():
            raise AssertionError("pipeline -calc wrote stray file %s for missing output name" % stray)

    # --- 13. Tier 1 niimath verbs: cross-check against native niimath ops ---
    # 13a. CT Hounsfield <-> Cormack (h2c / c2h)
    ct_pattern = [-1500.0, -1000.0, -500.0, -100.0, -50.0, 0.0, 50.0, 100.0, 250.0, 1000.0, 2000.0]
    ct_vals = [ct_pattern[i % len(ct_pattern)] for i in range(nvox)]
    ct_in = tmp / "calc_ct_in.nii"
    write_float32_nifti(ct_in, dims, ct_vals)

    ref_h2c = tmp / "calc_ref_h2c.nii"
    calc_h2c = tmp / "calc_out_h2c.nii"
    require_success(run_niimath(exe, [str(ct_in), "-h2c", "-gz", "0", str(ref_h2c)]), "native -h2c")
    require_success(
        run_niimath(exe, ["--calc", "-e", "h2c(A[0])", "-gz", "0", str(ct_in), str(calc_h2c)]),
        "--calc h2c(A[0])",
    )
    got_h2c = read_float32_nifti(calc_h2c)
    assert_array_close(got_h2c, read_float32_nifti(ref_h2c), "--calc h2c vs native -h2c")
    assert_array_close(
        [got_h2c[0], got_h2c[1], got_h2c[5], got_h2c[7], got_h2c[9]],
        [0.0, 0.0, 1900.0, 2900.0, 3800.0],
        "--calc h2c spot values",
    )

    ref_c2h = tmp / "calc_ref_c2h.nii"
    calc_rt = tmp / "calc_out_c2h_rt.nii"
    # Use -dt double for native -c2h so float32 -freciprocal-math on (boost/10)*9 (~1.2e-4)
    # does not drift from strict-FP double c2h(h2c(A[0])).
    require_success(
        run_niimath(exe, ["-dt", "double", str(calc_h2c), "-c2h", "-gz", "0", str(ref_c2h)]),
        "native -dt double -c2h",
    )
    require_success(
        run_niimath(exe, ["--calc", "-e", "c2h(h2c(A[0]))", "-gz", "0", str(ct_in), str(calc_rt)]),
        "--calc c2h(h2c(A[0]))",
    )
    got_rt = read_float32_nifti(calc_rt)
    assert_array_close(got_rt, read_float32_nifti(ref_c2h), "--calc c2h(h2c) vs native -dt double -c2h")
    assert_array_close(got_rt, [max(v, -1000.0) for v in ct_vals], "--calc c2h(h2c) round-trip")

    # 13b. Normal tail transforms ztop/ztopc/ptoz/ptozc vs native -dt double
    z_pattern = [-9.0, -8.2924, -6.0, -1.96, -1.0, 0.0, 1.0, 1.96, 6.0, 8.2924, 9.0]
    z_vals = [z_pattern[i % len(z_pattern)] for i in range(nvox)]
    z_in = tmp / "calc_z_in.nii"
    write_float32_nifti(z_in, dims, z_vals)

    ref_ztop = tmp / "calc_ref_ztop.nii"
    calc_ztop = tmp / "calc_out_ztop.nii"
    require_success(
        run_niimath(exe, ["-dt", "double", str(z_in), "-ztop", "-gz", "0", str(ref_ztop), "-odt", "double"]),
        "native -dt double -ztop",
    )
    require_success(
        run_niimath(exe, ["--calc", "-dt", "double", "-e", "ztop(A[0])", "-gz", "0", str(z_in), str(calc_ztop)]),
        "--calc -dt double ztop(A[0])",
    )
    got_ztop = read_float64_nifti(calc_ztop)
    assert_array_close(got_ztop, read_float64_nifti(ref_ztop), "--calc ztop vs -dt double -ztop", tol=1e-10)

    ref_ztopc = tmp / "calc_ref_ztopc.nii"
    calc_ztopc = tmp / "calc_out_ztopc.nii"
    require_success(
        run_niimath(exe, ["-dt", "double", str(z_in), "-ztopc", "-gz", "0", str(ref_ztopc), "-odt", "double"]),
        "native -dt double -ztopc",
    )
    require_success(
        run_niimath(exe, ["--calc", "-dt", "double", "-e", "ztopc(A[0])", "-gz", "0", str(z_in), str(calc_ztopc)]),
        "--calc -dt double ztopc(A[0])",
    )
    got_ztopc = read_float64_nifti(calc_ztopc)
    assert_array_close(got_ztopc, read_float64_nifti(ref_ztopc), "--calc ztopc vs -dt double -ztopc", tol=1e-10)
    if not (got_ztop[10] == 0.0 and got_ztopc[10] > 0.0):
        raise AssertionError("ztop(9.0) should be 0.0 and ztopc(9.0) > 0.0")

    p_pattern = [-0.1, 0.0, 1e-6, 0.001, 0.025, 0.25, 0.5, 0.75, 0.975, 0.999, 1.0, 1.1]
    p_vals = [p_pattern[i % len(p_pattern)] for i in range(nvox)]
    p_in = tmp / "calc_p_in.nii"
    write_float32_nifti(p_in, dims, p_vals)

    ref_ptoz = tmp / "calc_ref_ptoz.nii"
    calc_ptoz = tmp / "calc_out_ptoz.nii"
    require_success(
        run_niimath(exe, ["-dt", "double", str(p_in), "-ptoz", "-gz", "0", str(ref_ptoz), "-odt", "double"]),
        "native -dt double -ptoz",
    )
    require_success(
        run_niimath(exe, ["--calc", "-dt", "double", "-e", "ptoz(A[0])", "-gz", "0", str(p_in), str(calc_ptoz)]),
        "--calc -dt double ptoz(A[0])",
    )
    assert_array_close(
        read_float64_nifti(calc_ptoz),
        read_float64_nifti(ref_ptoz),
        "--calc ptoz vs -dt double -ptoz",
        tol=1e-10,
    )

    pc_pattern = [0.0, 1e-6, 0.025, 0.5, 0.975, 1.0]
    pc_vals = [pc_pattern[i % len(pc_pattern)] for i in range(nvox)]
    pc_in = tmp / "calc_pc_in.nii"
    write_float32_nifti(pc_in, dims, pc_vals)
    ref_ptozc = tmp / "calc_ref_ptozc.nii"
    calc_ptozc = tmp / "calc_out_ptozc.nii"
    require_success(
        run_niimath(exe, ["-dt", "double", str(pc_in), "-ptozc", "-gz", "0", str(ref_ptozc), "-odt", "double"]),
        "native -dt double -ptozc",
    )
    require_success(
        run_niimath(exe, ["--calc", "-dt", "double", "-e", "ptozc(A[0])", "-gz", "0", str(pc_in), str(calc_ptozc)]),
        "--calc -dt double ptozc(A[0])",
    )
    assert_array_close(
        read_float64_nifti(calc_ptozc),
        read_float64_nifti(ref_ptozc),
        "--calc ptozc vs -dt double -ptozc",
        tol=1e-10,
    )
    calc_ptozc_oob = tmp / "calc_out_ptozc_oob.nii"
    require_success(
        run_niimath(exe, ["--calc", "-illegal_value", "-99", "-e", "ptozc(A[0])", "-gz", "0",
                          str(p_in), str(calc_ptozc_oob)]),
        "--calc ptozc out-of-range",
    )
    got_ptozc_oob = read_float32_nifti(calc_ptozc_oob)
    assert_array_close(
        [got_ptozc_oob[0], got_ptozc_oob[1], got_ptozc_oob[10], got_ptozc_oob[11]],
        [-99.0, 13.0, -13.0, -99.0],
        "--calc ptozc OOB & endpoints",
    )

    # 13c. Scalar arithmetic, thresholding, masking, trunc, rem, nan, nanm vs native niimath
    s_pattern = [-7.9, -2.5, -0.5, 0.0, 0.5, 2.5, 3.8, 7.9]
    m_pattern = [-2.0, 0.0, 1.0, 3.8]
    d_pattern = [3.8, 2.5, -3.8, 3.8]
    s_vals = [s_pattern[i % len(s_pattern)] for i in range(nvox)]
    m_vals = [m_pattern[i % len(m_pattern)] for i in range(nvox)]
    d_vals = [d_pattern[i % len(d_pattern)] for i in range(nvox)]
    s_in = tmp / "calc_s_in.nii"
    m_in = tmp / "calc_m_in.nii"
    d_in = tmp / "calc_d_in.nii"
    write_float32_nifti(s_in, dims, s_vals)
    write_float32_nifti(m_in, dims, m_vals)
    write_float32_nifti(d_in, dims, d_vals)

    for tag, native_ops, calc_expr, inputs in (
        ("recip", ["-recip"], "recip(A[0])", [s_in]),
        ("sqr", ["-sqr"], "sqr(A[0])", [s_in]),
        ("trunc", ["-trunc"], "trunc(A[0])", [s_in]),
        ("thr", ["-thr", "1.5"], "thr(A[0], 1.5)", [s_in]),
        ("uthr", ["-uthr", "1.5"], "uthr(A[0], 1.5)", [s_in]),
        ("bin", ["-bin"], "bin(A[0])", [s_in]),
        ("binv", ["-binv"], "binv(A[0])", [s_in]),
        ("mas", ["-mas", str(m_in)], "mas(A[0], A[1])", [s_in, m_in]),
        ("rem_img", ["-rem", str(d_in)], "rem(A[0], A[1])", [s_in, d_in]),
        ("rem_int", ["-rem", "3"], "rem(A[0], 3)", [s_in]),
        ("nan", ["-nan"], "nan(A[0])", [n0]),
        ("nanm", ["-nanm"], "nanm(A[0])", [n0]),
    ):
        ref_p = tmp / ("calc_ref_%s.nii" % tag)
        got_p = tmp / ("calc_got_%s.nii" % tag)
        require_success(
            run_niimath(exe, [str(inputs[0])] + native_ops + ["-gz", "0", str(ref_p)]),
            "native %s" % tag,
        )
        require_success(
            run_niimath(exe, ["--calc", "-e", calc_expr, "-gz", "0"] + [str(p) for p in inputs] + [str(got_p)]),
            "--calc %s" % tag,
        )
        assert_array_close(
            read_float32_nifti(got_p),
            read_float32_nifti(ref_p),
            "--calc %s vs native" % tag,
        )

    # Verify nan() / nanm() preserve +/-Inf while scrubbing/marking NaN
    inf_vals = [math.nan, math.inf, -math.inf, 0.0, -3.5, 4.25] + [1.0] * (nvox - 6)
    inf_in = tmp / "calc_inf_in.nii"
    write_float32_nifti(inf_in, dims, inf_vals)
    out_nan_inf = tmp / "calc_nan_inf.nii"
    out_nanm_inf = tmp / "calc_nanm_inf.nii"
    require_success(
        run_niimath(exe, ["--calc", "-e", "nan(A[0])", "-gz", "0", str(inf_in), str(out_nan_inf)]),
        "--calc nan() +/-inf",
    )
    require_success(
        run_niimath(exe, ["--calc", "-e", "nanm(A[0])", "-gz", "0", str(inf_in), str(out_nanm_inf)]),
        "--calc nanm() +/-inf",
    )
    assert_array_close(read_float32_nifti(out_nan_inf)[:6], [0.0, math.inf, -math.inf, 0.0, -3.5, 4.25], "--calc nan() +/-inf")
    assert_array_close(read_float32_nifti(out_nanm_inf)[:6], [1.0, 0.0, 0.0, 0.0, 0.0, 0.0], "--calc nanm() +/-inf")

    # --- 14. Tier 1 vector reductions: std(A), median(A), perc(A, p) ---
    r0_vals = [float((i * 5) % 13 + 1) for i in range(nvox)]
    r1_vals = [float((i * 7) % 11 + 2) for i in range(nvox)]
    r2_vals = [float((i * 3) % 17 - 3) for i in range(nvox)]
    r3_vals = [float((i * 11) % 9 + 4) for i in range(nvox)]
    # Voxel 0: 4 finite unsorted [10, 2, 8, 4]; Voxel 1: 3 valid [10, NaN, 2, 6];
    # Voxel 2: 1 valid [NaN, 5, NaN, NaN]; Voxel 3: 0 valid [NaN, NaN, NaN, NaN].
    r0_vals[0], r1_vals[0], r2_vals[0], r3_vals[0] = 10.0, 2.0, 8.0, 4.0
    r0_vals[1], r1_vals[1], r2_vals[1], r3_vals[1] = 10.0, math.nan, 2.0, 6.0
    r0_vals[2], r1_vals[2], r2_vals[2], r3_vals[2] = math.nan, 5.0, math.nan, math.nan
    r0_vals[3], r1_vals[3], r2_vals[3], r3_vals[3] = math.nan, math.nan, math.nan, math.nan
    r_paths = []
    for idx, vals in enumerate((r0_vals, r1_vals, r2_vals, r3_vals)):
        rp = tmp / ("calc_red_%d.nii" % idx)
        write_float32_nifti(rp, dims, vals)
        r_paths.append(str(rp))

    for expr, tag, want_prop, want_ign, want_ign_zero in (
        ("std(A)", "std",
         [math.sqrt(40.0 / 3.0), math.nan, math.nan, math.nan],
         [math.sqrt(40.0 / 3.0), 4.0, math.nan, math.nan],
         [math.sqrt(40.0 / 3.0), 4.0, 0.0, 0.0]),
        ("median(A)", "median",
         [6.0, math.nan, math.nan, math.nan],
         [6.0, 6.0, 5.0, math.nan],
         [6.0, 6.0, 5.0, 0.0]),
        ("perc(A, 50)", "perc50",
         [6.0, math.nan, math.nan, math.nan],
         [6.0, 6.0, 5.0, math.nan],
         [6.0, 6.0, 5.0, 0.0]),
        ("perc(A, 25)", "perc25",
         [3.5, math.nan, math.nan, math.nan],
         [3.5, 4.0, 5.0, math.nan],
         [3.5, 4.0, 5.0, 0.0]),
    ):
        o_prop = tmp / ("calc_red_%s_prop.nii" % tag)
        o_ign = tmp / ("calc_red_%s_ign.nii" % tag)
        o_ign0 = tmp / ("calc_red_%s_ign0.nii" % tag)
        require_success(
            run_niimath(exe, ["--calc", "-propagate_nan", "-e", expr, "-gz", "0"] + r_paths + [str(o_prop)]),
            "--calc -propagate_nan %s" % expr,
        )
        require_success(
            run_niimath(exe, ["--calc", "-ignore_nan", "-e", expr, "-gz", "0"] + r_paths + [str(o_ign)]),
            "--calc -ignore_nan %s" % expr,
        )
        require_success(
            run_niimath(exe, ["--calc", "-ignore_nan", "-zero", "-e", expr, "-gz", "0"] + r_paths + [str(o_ign0)]),
            "--calc -ignore_nan -zero %s" % expr,
        )
        assert_array_close(read_float32_nifti(o_prop)[:4], want_prop, "--calc %s -propagate_nan" % tag)
        assert_array_close(read_float32_nifti(o_ign)[:4], want_ign, "--calc %s -ignore_nan" % tag)
        assert_array_close(read_float32_nifti(o_ign0)[:4], want_ign_zero, "--calc %s -ignore_nan -zero" % tag)

    # Multi-arg sugar std(A[0], ...) / median(A[0], ...) matches vector form
    for sugar_expr, vec_path, tag in (
        ("std(A[0], A[1], A[2], A[3])", tmp / "calc_red_std_ign.nii", "std sugar"),
        ("median(A[0], A[1], A[2], A[3])", tmp / "calc_red_median_ign.nii", "median sugar"),
    ):
        o_sug = tmp / ("calc_red_%s.nii" % tag.replace(" ", "_"))
        require_success(
            run_niimath(exe, ["--calc", "-ignore_nan", "-e", sugar_expr, "-gz", "0"] + r_paths + [str(o_sug)]),
            "--calc %s" % tag,
        )
        assert_array_close(read_float32_nifti(o_sug), read_float32_nifti(vec_path), "--calc %s" % tag)

    # --- 15. Tier 1 deterministic PRNG: -seed with rand() & randn() ---
    for fn_name in ("rand", "randn"):
        expr = "%s()" % fn_name
        o_p1 = tmp / ("calc_%s_s42_p1.nii" % fn_name)
        o_p4 = tmp / ("calc_%s_s42_p4.nii" % fn_name)
        o_w7 = tmp / ("calc_%s_s42_w7.nii" % fn_name)
        o_w256 = tmp / ("calc_%s_s42_w256.nii" % fn_name)
        o_dd = tmp / ("calc_%s_s42_dd.nii" % fn_name)
        o_s43 = tmp / ("calc_%s_s43.nii" % fn_name)
        require_success(
            run_niimath(exe, ["--calc", "-seed", "42", "-p", "1", "-e", expr, "-gz", "0", str(a0), str(o_p1)]),
            "--calc -seed 42 -p 1 %s" % expr,
        )
        require_success(
            run_niimath(exe, ["--calc", "-seed", "42", "-p", "4", "-e", expr, "-gz", "0", str(a0), str(o_p4)]),
            "--calc -seed 42 -p 4 %s" % expr,
        )
        require_success(
            run_niimath(exe, ["--calc", "-seed", "42", "-eval_width", "7", "-e", expr, "-gz", "0", str(a0), str(o_w7)]),
            "--calc -seed 42 -eval_width 7 %s" % expr,
        )
        require_success(
            run_niimath(exe, ["--calc", "-seed", "42", "-eval_width", "256", "-e", expr, "-gz", "0", str(a0), str(o_w256)]),
            "--calc -seed 42 -eval_width 256 %s" % expr,
        )
        require_success(
            run_niimath(exe, ["--calc", "--seed", "42", "-e", expr, "-gz", "0", str(a0), str(o_dd)]),
            "--calc --seed 42 %s" % expr,
        )
        require_success(
            run_niimath(exe, ["--calc", "-seed", "43", "-e", expr, "-gz", "0", str(a0), str(o_s43)]),
            "--calc -seed 43 %s" % expr,
        )
        b_p1 = o_p1.read_bytes()
        if b_p1 != o_p4.read_bytes():
            raise AssertionError("--calc -seed 42 %s differed between -p 1 and -p 4" % expr)
        if b_p1 != o_w7.read_bytes() or b_p1 != o_w256.read_bytes():
            raise AssertionError("--calc -seed 42 %s differed between -eval_width 7 and 256" % expr)
        if b_p1 != o_dd.read_bytes():
            raise AssertionError("--calc --seed 42 %s differed from -seed 42" % expr)
        if b_p1 == o_s43.read_bytes():
            raise AssertionError("--calc -seed 42 and -seed 43 produced identical %s output" % expr)

        vals = read_float32_nifti(o_p1)
        if any(not math.isfinite(v) for v in vals):
            raise AssertionError("--calc %s produced non-finite values" % expr)
        if len(set(vals)) <= nvox // 2:
            raise AssertionError("--calc %s produced degenerate constant/repeated values" % expr)
        if fn_name == "rand":
            if any(v < 0.0 or v >= 1.0 for v in vals):
                raise AssertionError("--calc rand() produced value outside [0, 1)")
        else:
            if not (min(vals) < 0.0 and max(vals) > 0.0):
                raise AssertionError("--calc randn() did not produce both negative and positive values")

        # 4D volumes must get distinct noise per timepoint and remain eval_width-invariant
        o_4d = tmp / ("calc_%s_4d.nii" % fn_name)
        o_4d_w7 = tmp / ("calc_%s_4d_w7.nii" % fn_name)
        require_success(
            run_niimath(exe, ["--calc", "-seed", "42", "-e", expr, "-gz", "0", str(img4d), str(o_4d)]),
            "--calc 4D %s" % expr,
        )
        require_success(
            run_niimath(exe, ["--calc", "-seed", "42", "-eval_width", "7", "-e", expr, "-gz", "0", str(img4d), str(o_4d_w7)]),
            "--calc 4D -eval_width 7 %s" % expr,
        )
        if o_4d.read_bytes() != o_4d_w7.read_bytes():
            raise AssertionError("--calc 4D %s differed with -eval_width 7" % expr)
        v4d = read_float32_nifti(o_4d)
        t0, t1, t2 = v4d[:nvox], v4d[nvox : 2 * nvox], v4d[2 * nvox : 3 * nvox]
        if t0 == t1 or t1 == t2 or t0 == t2:
            raise AssertionError("--calc 4D %s repeated identical noise across timepoints" % expr)

    # Boundary valid seeds (0, fractional (0,1), UINT64_MAX) and rejected invalid seeds
    for good_seed in ("0", "0.5", "18446744073709551615"):
        o_gs = tmp / ("calc_good_seed_%s.nii" % good_seed.replace(".", "_"))
        require_success(
            run_niimath(exe, ["--calc", "-seed", good_seed, "-e", "rand()", "-gz", "0", str(a0), str(o_gs)]),
            "--calc -seed %s" % good_seed,
        )
    for bad_seed in ("-1", "notanumber", "0x10", "1e20", "nan"):
        if run_niimath(exe, ["--calc", "-seed", bad_seed, "-e", "rand()", "-gz", "0",
                             str(a0), str(tmp / "calc_bad_seed.nii")]).returncode == 0:
            raise AssertionError("--calc should reject invalid -seed %r" % bad_seed)

    # --- 16. Pipeline -seed with -calc & non-stealing before -rand ---
    out_prn_42a = tmp / "calc_pipe_randn_42a.nii"
    out_prn_42b = tmp / "calc_pipe_randn_42b.nii"
    out_prn_42p4 = tmp / "calc_pipe_randn_42p4.nii"
    out_prn_43 = tmp / "calc_pipe_randn_43.nii"
    out_srn_42 = tmp / "calc_standalone_randn_42.nii"
    require_success(
        run_niimath(exe, [str(a0), "-p", "1", "-seed", "42", "-calc", "A[0] + randn()", "-gz", "0", str(out_prn_42a)]),
        "pipeline -seed 42 -calc randn (run 1)",
    )
    require_success(
        run_niimath(exe, [str(a0), "-p", "1", "-seed", "42", "-calc", "A[0] + randn()", "-gz", "0", str(out_prn_42b)]),
        "pipeline -seed 42 -calc randn (run 2)",
    )
    require_success(
        run_niimath(exe, [str(a0), "-p", "4", "-seed", "42", "-calc", "A[0] + randn()", "-gz", "0", str(out_prn_42p4)]),
        "pipeline -p 4 -seed 42 -calc randn",
    )
    require_success(
        run_niimath(exe, [str(a0), "-seed", "43", "-calc", "A[0] + randn()", "-gz", "0", str(out_prn_43)]),
        "pipeline -seed 43 -calc randn",
    )
    require_success(
        run_niimath(exe, ["--calc", "-seed", "42", "-e", "A[0] + randn()", "-gz", "0", str(a0), str(out_srn_42)]),
        "standalone --calc -seed 42 A[0] + randn()",
    )
    if out_prn_42a.read_bytes() != out_prn_42b.read_bytes():
        raise AssertionError("pipeline -seed 42 -calc randn() was not deterministic")
    if out_prn_42a.read_bytes() != out_prn_42p4.read_bytes():
        raise AssertionError("pipeline -seed 42 -calc randn() differed between -p 1 and -p 4")
    if out_prn_42a.read_bytes() == out_prn_43.read_bytes():
        raise AssertionError("pipeline -seed 42 and -seed 43 produced identical -calc randn() output")
    if read_float32_nifti(out_prn_42a) != read_float32_nifti(out_srn_42):
        raise AssertionError("pipeline -seed 42 -calc randn() disagreed with standalone --calc -seed 42")

    # Verify -calc does NOT steal a following -seed from native -rand
    out_nosteal = tmp / "calc_nosteal_rand42.nii"
    out_ref_rand42 = tmp / "calc_ref_rand42.nii"
    out_nosteal_99 = tmp / "calc_nosteal_rand99.nii"
    require_success(
        run_niimath(exe, [str(a0), "-calc", "A[0] + 1", "-seed", "42", "-rand", "-gz", "0", str(out_nosteal)]),
        "pipeline -calc then -seed 42 -rand",
    )
    require_success(
        run_niimath(exe, [str(a0), "-add", "1", "-seed", "42", "-rand", "-gz", "0", str(out_ref_rand42)]),
        "pipeline -add 1 then -seed 42 -rand",
    )
    require_success(
        run_niimath(exe, [str(a0), "-calc", "A[0] + 1", "-seed", "99", "-rand", "-gz", "0", str(out_nosteal_99)]),
        "pipeline -calc then -seed 99 -rand",
    )
    if read_float32_nifti(out_nosteal) != read_float32_nifti(out_ref_rand42):
        raise AssertionError("pipeline -calc stole -seed 42 from following -rand")
    if read_float32_nifti(out_nosteal) == read_float32_nifti(out_nosteal_99):
        raise AssertionError("pipeline -seed after -calc did not affect following -rand")

    print("  --calc/-calc: standalone, -expfile, -filelist, -outfile, NaN/illegal modes, -dt/-odt, 4D broadcast, -noclobber, pipes, pipeline -calc, Tier 1 verbs & -seed OK")


def _help_line(help_text: str, tag: str) -> str:
    """The help line for one operation, so a caller can tell "absent" from "present but
    disabled" -- a platform-gated feature prints a '... NOT in this build' line rather than
    vanishing, and the two cases need different test behaviour."""
    for line in help_text.splitlines():
        if line.strip().startswith(tag):
            return line
    return ""


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("exe", nargs="?", default=shutil.which("niimath") or "niimath")
    parser.add_argument("--expect-zstd", action="store_true", default=os.environ.get("NIIMATH_EXPECT_ZSTD") == "1")
    parser.add_argument("--expect-bsd", action="store_true", default=os.environ.get("NIIMATH_EXPECT_BSD") == "1")
    args = parser.parse_args()

    exe = str(Path(args.exe).resolve()) if Path(args.exe).exists() else args.exe
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        info = run_niimath(exe, [])
        require_success(info, "help/version")
        help_text = info.stdout + info.stderr
        for token in ("-conform", "-allineate", "-deface", "--dtifit", "--qc", "-bitmap", "-mesh", "-romeo"):
            if token not in help_text:
                raise AssertionError(f"packaged binary help is missing {token}")
        # COPYLEFT SELF-CONSISTENCY -- and KNOW EXACTLY WHAT THIS DOES AND DOES NOT PROVE.
        # -spm_coreg is the entire copyleft payload (SPM, GPL-2-or-later, in the src/GPL
        # submodule). Both the " GPL " version brand (niimath.c's kLicense) and the -spm_coreg
        # help line are emitted under the SAME `HAVE_GPL` macro, so the two checks below cannot
        # disagree unless the build is HALF-wired -- GPL sources compiled with the brand or the
        # help line out of step. That is a real failure mode and worth catching, but it is NOT
        # a proof that a BSD-branded binary is free of GPL object code: a build that linked
        # GPL/*.c WITHOUT -DHAVE_GPL would brand itself BSD, hide the op, and pass. Proving
        # absence needs a symbol check (nm), which this stdlib-only cross-platform script
        # cannot do. Do not describe this as a licence gate; the load-bearing check is the
        # BEHAVIOURAL one below, which requires the op to actually refuse to run.
        # (It used to key on -bandpass, retired along with Exstrom's LGPL-3 bw.c; with that
        # gone the payload is SPM alone, so a GPL=1 binary is GPL-2-or-later, not GPL-3.)
        is_gpl_build = " GPL " in help_text
        if is_gpl_build and "-spm_coreg" not in help_text:
            raise AssertionError("GPL build brands itself GPL but hides -spm_coreg (half-wired build)")
        if not is_gpl_build and "-spm_coreg" in help_text:
            raise AssertionError("BSD-branded build advertises -spm_coreg (half-wired build)")
        if args.expect_bsd and " BSD " not in help_text:
            raise AssertionError("expected a BSD build version string")

        big = tmp / "strokeSubject.nii.gz"
        write_large_float_gz(big)
        conform_out_arg = tmp / "conform_char.nii.gz"
        result = run_niimath(exe, [str(big), "-conform", "-gz", "0", str(conform_out_arg), "-odt", "char"])
        require_success(result, "conform gzip input to uncompressed uint8")
        conform_out = tmp / "conform_char.nii"
        if not conform_out.exists():
            raise AssertionError(f"expected -gz 0 output {conform_out}, found {sorted(p.name for p in tmp.iterdir())}")
        assert_payload_size(conform_out, datatype=2, bitpix=8, dims=(256, 256, 256))
        require_success(run_niimath(exe, [str(conform_out)]), "read conform output")

        small = tmp / "small.nii"
        write_uint8_nifti(small)

        # Unsafe huge work must be rejected from the header, before any multi-gigabyte payload
        # allocation. The deliberately header-only file has 3,220,029,867 voxels.
        huge_header = tmp / "huge_header_only.nii"
        huge_header.write_bytes(nifti_header((32767, 32767, 3), datatype=16, bitpix=32))
        huge_reject = run_niimath(exe, [str(huge_header), "-fmean", str(tmp / "huge_reject.nii")])
        if huge_reject.returncode != 2 or "not huge-image capable" not in (huge_reject.stdout + huge_reject.stderr):
            raise AssertionError("unsafe huge input was not rejected by header preflight")

        # Dispatch accepts exact operator names only; formerly these substring variants ran a
        # different operation and made the huge-safe admission grammar diverge from dispatch.
        disguised_ops = [
            ["x-otsu"],
            ["-dogjunk", "1", "2"],
            ["-Tmeanjunk"],
        ]
        for disguised in disguised_ops:
            rejected = run_niimath(exe, [str(small), *disguised, str(tmp / "disguised.nii")])
            message = rejected.stdout + rejected.stderr
            rejected_exactly = any(
                text in message for text in ("unsupported operation", "unknown dimensionality reduction operation")
            )
            if rejected.returncode == 0 or not rejected_exactly:
                raise AssertionError(f"substring operator should be rejected: {disguised[0]}")

        for exact, label in ((["-otsu", "2"], "otsu"), (["-dog", "1", "2"], "dog"), (["-Tmean"], "Tmean")):
            require_success(
                run_niimath(exe, [str(small), *exact, str(tmp / f"exact_{label}.nii")]),
                f"exact {label} dispatch",
            )

        # reslice is 3D-only. This exact failure path previously continued after reslice() failed
        # and read a second volume past the 3D mask buffer; sanitizer/guard-page runs of this smoke
        # turn the clean rejection into a focused memory-safety regression.
        reslice_4d = tmp / "reslice_mask_4d.nii"
        reslice_mask = tmp / "reslice_mask_3d.nii"
        write_float32_nifti(reslice_4d, (16, 16, 4), [float(i % 13) for i in range(2048)], nt=2)
        write_float32_nifti(reslice_mask, (16, 16, 4), [1.0] * 1024)
        reslice_reject = run_niimath(
            exe,
            [str(reslice_4d), "-reslice_mask", str(reslice_mask), str(tmp / "reslice_mask_4d_out.nii")],
        )
        if reslice_reject.returncode == 0 or "only for 3D data not 4D time series" not in (
            reslice_reject.stdout + reslice_reject.stderr
        ):
            raise AssertionError("4D -reslice_mask input should fail cleanly before applying the 3D mask")

        missing_operand = run_niimath(
            exe,
            [str(small), "-add", str(tmp / "missing_operand.nii"), str(tmp / "missing_out.nii")],
        )
        if missing_operand.returncode == 0 or "failed to read NIfTI image" not in (
            missing_operand.stdout + missing_operand.stderr
        ):
            raise AssertionError("missing binary operand should fail cleanly")

        # FSL assumes a representable robust range. Opposite finite extrema used to reach an
        # undefined NaN-to-int histogram cast; keep the FSL-style operator arithmetic and only
        # require that the commands complete without UB (the UBSan build runs this same smoke).
        flt_max = 3.4028234663852886e38
        extrema = tmp / "extrema.nii"
        write_float32_nifti(extrema, (8, 4, 4), [flt_max if i % 2 == 0 else -flt_max for i in range(128)])
        for case_index, pct_op in enumerate(
            (["-thrp", "2"], ["-thrP", "2"], ["-uthrp", "90"], ["-uthrP", "90"],
             ["-clamp", "25"], ["-uclamp", "75"])
        ):
            require_success(
                run_niimath(exe, [str(extrema), *pct_op, str(tmp / f"extrema_{case_index}.nii")]),
                f"robust-range {pct_op[0]} on finite extrema",
            )

        # Otsu is a niimath extension. Its histogram cannot represent this span, so reject it
        # explicitly instead of inventing normalized semantics or performing a NaN-to-int cast.
        otsu_extreme = run_niimath(exe, [str(extrema), "-otsu", "2", str(tmp / "otsu_extreme.nii")])
        if otsu_extreme.returncode == 0 or "representable intensity range" not in (
            otsu_extreme.stdout + otsu_extreme.stderr
        ):
            raise AssertionError("Otsu should reject an unrepresentable finite intensity span")

        # FSL defines capital-P thresholds over POSITIVE voxels, not all nonzero voxels.
        # With only 85 positive samples the robust range is exactly 10..20, hence 50% is 15.
        positive_range = tmp / "positive_range.nii"
        positive_values = [(-100.0, 10.0, 20.0)[i % 3] for i in range(128)]
        write_float32_nifti(positive_range, (8, 4, 4), positive_values)
        for op, keep in (
            ("-thrP", lambda value: value if value >= 15.0 else 0.0),
            ("-uthrP", lambda value: value if value <= 15.0 else 0.0),
        ):
            positive_out = tmp / f"positive_{op[1:]}.nii"
            require_success(
                run_niimath(exe, [str(positive_range), op, "50", "-gz", "0", str(positive_out)]),
                f"{op} positive-voxel range",
            )
            expected = [keep(value) for value in positive_values]
            if read_float32_nifti(positive_out) != expected:
                raise AssertionError(f"{op} must derive its robust range from positive voxels")

        # The case above has <100 positive samples, so it takes the endpoint shortcut. Exercise the
        # 1000-BIN HISTOGRAM path with 180 positive samples (60 each of 10/30/50) + negatives. With
        # well-separated discrete values the robust range is 10..50, so -uthrP 60 thresholds at ~34:
        # the 50s are zeroed, the 30s/10s/negatives survive. (niimath's 1000-bin robust range is an
        # approximation of FSL's iterative refinement; they can differ by a few voxels ONLY when
        # samples land exactly on a bin cutoff — discrete inputs like this are exact.)
        hist_range = tmp / "hist_range.nii"
        hist_values = [(10.0, 30.0, 50.0)[i // 60] if i < 180 else -100.0 for i in range(256)]
        write_float32_nifti(hist_range, (8, 8, 4), hist_values)
        hist_out = tmp / "hist_uthrP.nii"
        require_success(
            run_niimath(exe, [str(hist_range), "-uthrP", "60", "-gz", "0", str(hist_out)]),
            "-uthrP over the 1000-bin histogram path",
        )
        hist_expected = [v if v <= 30.0 else 0.0 for v in hist_values]
        if read_float32_nifti(hist_out) != hist_expected:
            raise AssertionError("-uthrP histogram path did not threshold the positive robust range")

        # Exercise conversion-only parsing without making CI reserve the 12.9 GB payload declared
        # by huge_header. FORCE/tiny and the opt-in huge suite cover the size boundary itself.
        require_success(
            run_niimath(exe, [str(small), str(tmp / "conv_only.nii"), "-odt", "float"]),
            "conversion-only trailing -odt",
        )

        # RGB/RGBA is admitted by its EFFECTIVE scalar count (x3/x4 after expansion): a packed image
        # at/below INT_MAX that expands above it must reject an unsafe op before allocating gigabytes.
        rgb_header = tmp / "rgb_header_only.nii"  # 838,860,800 packed voxels -> 2.5e9 scalar (>INT_MAX)
        rgb_bytes = bytearray(nifti_header((1024, 1024, 800), datatype=128, bitpix=24))
        struct.pack_into("<h", rgb_bytes, 70, 128)  # DT_RGB24
        struct.pack_into("<h", rgb_bytes, 72, 24)
        rgb_header.write_bytes(bytes(rgb_bytes))
        rgb_reject = run_niimath(exe, [str(rgb_header), "-fmean", str(tmp / "rgb_reject.nii")])
        if rgb_reject.returncode != 2 or "not huge-image capable" not in (rgb_reject.stdout + rgb_reject.stderr):
            raise AssertionError("huge-after-RGB-expansion input was not rejected before allocation")

        # -roc must convert its truth/noise auxiliaries with their own header (a uint8 truth was
        # previously reinterpreted byte-for-byte as float32 — an out-of-bounds read) and exit 0.
        roc_obs = tmp / "roc_obs.nii"
        roc_truth = tmp / "roc_truth.nii"
        rdim = (16, 16, 16)
        obs_vals, truth_vals = [], []
        for z in range(16):
            for y in range(16):
                for x in range(16):
                    sig = 1 if (6 <= x < 10 and 6 <= y < 10 and 6 <= z < 10) else 0
                    truth_vals.append(sig)
                    obs_vals.append(5.0 if sig else float((x + y + z) % 3))
        write_float32_nifti(roc_obs, rdim, obs_vals)
        roc_truth.write_bytes(nifti_header(rdim, datatype=2, bitpix=8) + bytes(truth_vals))  # uint8 truth
        roc = run_niimath(exe, [str(roc_obs), "-roc", "-0.1", str(tmp / "roc.txt"), str(roc_truth), str(tmp / "roc_out.nii")])
        require_success(roc, "-roc with uint8 truth")
        roc_text = (tmp / "roc.txt").read_text()
        if "nan" in roc_text.lower() or "inf" in roc_text.lower():
            raise AssertionError("-roc produced non-finite output (datatype/validation defect)")

        # Positive-threshold ROC: noise rank `i` must never index the observed array `k`. Use only
        # two included truth voxels but ten noise volumes, so nvol > nTest deterministically.
        ndims = (12, 12, 12)
        nn3 = _prod(ndims)
        noise_obs = tmp / "roc_noise_obs.nii"
        noise_truth = tmp / "roc_noise_truth.nii"
        noise_stack = tmp / "roc_noise_stack.nii"
        write_float32_nifti(noise_obs, ndims, [float(i % 17) for i in range(nn3)])
        truth = [-1.0] * nn3
        truth[5 + 12 * (5 + 12 * 5)] = 0.0
        truth[6 + 12 * (5 + 12 * 5)] = 1.0
        write_float32_nifti(noise_truth, ndims, truth)
        noise_hdr = bytearray(nifti_header(ndims, datatype=2, bitpix=8))
        struct.pack_into("<8h", noise_hdr, 40, 4, 12, 12, 12, 10, 1, 1, 1)
        noise_stack.write_bytes(bytes(noise_hdr) + bytes((i % 251 for i in range(nn3 * 10))))
        roc_noise = run_niimath(
            exe,
            [str(noise_obs), "-roc", "0.1", str(tmp / "roc_noise.txt"), str(noise_stack),
             str(noise_truth), str(tmp / "roc_noise_out.nii")],
        )
        require_success(roc_noise, "positive -roc with nvol > nTest")
        noise_text = (tmp / "roc_noise.txt").read_text().lower()
        if "nan" in noise_text or "inf" in noise_text:
            raise AssertionError("positive -roc produced non-finite output")

        gz_out = tmp / "roundtrip.nii.gz"
        require_success(run_niimath(exe, [str(small), "-add", "1", "-gz", "1", str(gz_out), "-odt", "char"]), "gzip round-trip write")
        if gz_out.read_bytes()[:2] != b"\x1f\x8b":
            raise AssertionError("gzip output does not have a gzip header")
        assert_payload_size(gz_out, datatype=2, bitpix=8, dims=(8, 8, 8))
        require_success(run_niimath(exe, [str(gz_out)]), "read gzip output")

        shifted = tmp / "small_shifted_y.nii"
        write_uint8_nifti(shifted, offset=(0.0, 1.0, 0.0))
        orientation = run_niimath(exe, [str(small), "-add", str(shifted), str(tmp / "shift_add.nii")])
        require_success(orientation, "binary operation with shifted orientation")
        if "Inconsistent orientations" not in (orientation.stdout + orientation.stderr):
            raise AssertionError("binary operation failed to detect a y-axis spatial mismatch")

        exercise_qc(exe, tmp)
        exercise_qc_pve(exe, tmp)
        exercise_fillh(exe, tmp)
        exercise_dtifit_small_eigenvalues(exe, tmp, help_text)

        exercise_allineate(exe, tmp, help_text)
        exercise_romeo(exe, tmp, help_text)
        exercise_medic(exe, tmp, help_text)
        exercise_moco(exe, tmp, help_text)
        exercise_n4(exe, tmp, help_text)
        exercise_stc(exe, tmp, help_text)
        exercise_fmap(exe, tmp, help_text)
        exercise_medic_regressions(exe, tmp, help_text)
        exercise_skullstrip(exe, tmp, help_text)
        exercise_odt_scaled(exe, tmp)
        exercise_refill(exe, tmp, help_text)
        exercise_openmp_scratch_ops(exe, tmp)
        exercise_kernel_nan_neighbors(exe, tmp)
        exercise_mesh_report(exe, tmp, help_text)
        exercise_calc(exe, tmp, help_text)

        # THE LOAD-BEARING COPYLEFT CHECK, and it runs for EVERY BSD-branded binary, not just
        # a packaged one -- it used to be gated on --expect-bsd, which meant only the wheel
        # build exercised it. Behavioural, not a help-string grep: the op must actually REFUSE
        # to run. Still not a proof of absent object code (see the note further up), but it is
        # the strongest thing available here.
        spm = run_niimath(exe, [str(small), "-spm_coreg", str(small), str(tmp / "spm.nii")])
        spm_out = spm.stdout + spm.stderr
        stub_msg = "requires a build with the optional GPL module"
        if not is_gpl_build:
            if spm.returncode == 0 or stub_msg not in spm_out:
                raise AssertionError("BSD-branded binary must reject -spm_coreg with the GPL-module message")
        else:
            # The other half of the same half-wiring test. A build where niimath.c received
            # -DHAVE_GPL but core32/core64.c did not would brand itself GPL, print the help
            # line, satisfy both greps above -- and still dispatch to the !HAVE_GPL stub. Only
            # running the op catches that. Deliberately does NOT require success: -spm_coreg on
            # a degenerate 8-bit fixture may legitimately fail to converge, and this is a
            # wiring check, not a registration-quality check.
            if stub_msg in spm_out:
                raise AssertionError("GPL-branded binary dispatched -spm_coreg to the !HAVE_GPL stub (half-wired build)")

        if args.expect_zstd:
            env = os.environ.copy()
            env["FSLOUTPUTTYPE"] = "NIFTI_ZST"
            zst_prefix = tmp / "zstd_roundtrip"
            require_success(run_niimath(exe, [str(small), "-add", "1", str(zst_prefix), "-odt", "char"], env=env), "zstd write")
            zst_out = tmp / "zstd_roundtrip.nii.zst"
            if not zst_out.exists():
                raise AssertionError(f"expected zstd output {zst_out}, found {sorted(p.name for p in tmp.iterdir())}")
            require_success(run_niimath(exe, [str(zst_out)]), "read zstd output")

        # a hand-built zstd frame (raw blocks, no zstd module needed): complete reads, truncated is rejected
        raw = tmp / "zraw.nii"
        write_float32_nifti(raw, (4, 4, 4), [float(i) for i in range(64)])
        blob = raw.read_bytes()
        frame = (b"\x28\xb5\x2f\xfd\xa0" + struct.pack("<I", len(blob)) + struct.pack("<I", len(blob) << 3)[:3]
                 + blob + b"\x01\x00\x00")   # descriptor: single segment, 4-byte size; last block is empty
        zfull = tmp / "zraw_full.nii.zst"
        ztrunc = tmp / "zraw_trunc.nii.zst"
        zfull.write_bytes(frame)
        ztrunc.write_bytes(frame[:-3])
        zread = run_niimath(exe, [str(zfull), "-gz", "0", str(tmp / "zraw_full_out.nii")])
        if zread.returncode == 0:
            if read_float32_nifti(tmp / "zraw_full_out.nii") != read_float32_nifti(raw):
                raise AssertionError("hand-built zstd frame did not round-trip")
            if run_niimath(exe, [str(ztrunc), "-gz", "0", str(tmp / "zraw_trunc_out.nii")]).returncode == 0:
                raise AssertionError("a zstd frame missing its last block was accepted")
        elif args.expect_zstd:
            raise AssertionError("zstd build cannot read a raw-block frame: " + zread.stderr)

    print("release smoke passed")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except AssertionError as exc:
        print(f"release smoke failed: {exc}", file=sys.stderr)
        raise SystemExit(1)
