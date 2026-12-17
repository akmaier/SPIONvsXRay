"""Single-scan CNR for Study A and Study B (2D), matching the E5 (3D) definition.

A real experiment has ONE scan: repeating it only adds dose. So each cell is one noise
draw, and CNR = iron delta-HU / voxel standard deviation of the local background in that
same image. The earlier results (results/detectability/) instead divided by the spread
of the insert MEAN over 30 repeated scans; they are left untouched.

Noise is reported three ways, all from the one scan:
  noise        voxel std of the local annulus in the scan itself (what one measures)
  noise_diff   the same annulus on (noisy - noise-free), as scripts/run_e5_3d.py does
  noise_obj    object level: std of (ROI mean - local annulus mean), the same estimator
               as delta-HU, over ROI positions at the insert ring radius in that image

Run:  .venv/bin/python scripts/run_single_scan_cnr.py   -> results/single_scan/
"""
import json
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))
os.chdir(os.path.join(ROOT, "src"))

import conrad_backend
conrad_backend.setup()
import conrad_ct
import conrad_phantom
import conrad_project as cp
import run_detectability as rd
from config import CELL_DENSITY_LEVELS, DOSE_LEVELS, DETECTORS

SEED = 0
OUT = os.path.join(ROOT, "results", "single_scan")


def annulus_std(img, ref, geo, ins, inner=15.0, outer=22.0):
    """Voxel std [HU] of the local annulus of img, scaled by the mean of ref."""
    n = img.shape[0]; sp = geo["voxel_mm"]
    yy, xx = np.mgrid[0:n, 0:n]
    cx, cy = ins["center_mm"]
    r = np.hypot(xx - cx / sp - n / 2.0, yy - cy / sp - n / 2.0) * sp
    m = (r >= inner) & (r <= outer)
    mu = ref[m]
    keep = mu <= cp.BG_BONE_CUT * np.median(mu)      # drop the bone rod
    return 1000.0 * float(img[m][keep].std()) / float(mu[keep].mean())


def object_std(diff, nf, geo, ring=(45.0, 55.0), roi=8.0, inner=15.0, outer=22.0):
    """Std [HU] of the delta-HU estimator over ROI positions within one noise image."""
    n = diff.shape[0]; sp = geo["voxel_mm"]
    yy, xx = np.mgrid[0:n, 0:n]
    r = np.hypot(xx - n // 2, yy - n // 2) * sp
    disc, ann = (r <= roi).astype(float), ((r >= inner) & (r <= outer)).astype(float)
    kern = np.fft.ifftshift(disc / disc.sum() - ann / ann.sum())
    est = np.fft.ifft2(np.fft.fft2(diff) * np.conj(np.fft.fft2(kern))).real
    water = float(nf[r <= 25.0].mean())
    return 1000.0 * float(est[(r >= ring[0]) & (r <= ring[1])].std()) / water


def run_cell(study, sp, with_bone, density=None):
    kw = dict(study_b=True) if study == "b" else dict(loading=True, density=density)
    _, inserts = conrad_phantom.build_phantom(with_bone=with_bone, **kw)
    geo = conrad_ct.fan_geometry(n_pix=512, short_scan=True)
    base, geo = cp.project_base_materials(inserts, geo)
    rows = []
    for dose, n0 in DOSE_LEVELS.items():
        acc = rd.polychromatic_accumulators(base, kvp=sp["kvp"], filters=sp["filters"],
                                            n0=n0, bin_edges=sp["bin_edges"])
        for det in DETECTORS.types:
            bh = rd.bh_poly_for(acc, det)
            rec = np.asarray(conrad_ct.fbp(rd.line_integral(acc, det, SEED, bh), geo))
            nf = np.asarray(conrad_ct.fbp(
                rd.line_integral(acc, det, SEED, bh, noiseless=True), geo))
            no = object_std(rec - nf, nf, geo)
            nf_hu = {m["name"]: m["iron_delta_hu"] for m in cp.measure_inserts(nf, geo, inserts)}
            for m in cp.measure_inserts(rec, geo, inserts):
                if not m["c_fe"] > 0:
                    continue
                d, dn = m["iron_delta_hu"], nf_hu[m["name"]]
                if study == "b":                      # vessel beam-hardening gap only
                    d, _ = rd._vessel_effects(m["c_fe"], d, 0.0, kvp=sp["kvp"], filters=sp["filters"])
                    dn, _ = rd._vessel_effects(m["c_fe"], dn, 0.0, kvp=sp["kvp"], filters=sp["filters"])
                nd = annulus_std(rec - nf, nf, geo, m)
                rows.append(dict(study=study, detector=det, dose=dose, with_bone=with_bone,
                                 config=m["name"], vessel_level=m.get("vessel_level"),
                                 c_fe=m["c_fe"], delta_hu=d, delta_hu_noisefree=dn,
                                 noise=m["hu_noise"], noise_diff=nd,
                                 noise_obj=no, cnr=d / m["hu_noise"],
                                 cnr_diff=dn / nd, cnr_obj=dn / no))
    return rows


def main():
    os.makedirs(OUT, exist_ok=True)
    for name in ("optimum", "baseline"):
        sp = rd.load_spectrum(name)
        for study in ("a", "b"):
            rows = []
            for bone in (False, True):
                for dk, d in (CELL_DENSITY_LEVELS.items() if study == "a" else [(None, None)]):
                    cell = run_cell(study, sp, bone, d)
                    for r in cell:
                        r["cell_density"] = dk
                    rows += cell
                    print(name, study, dk, "bone", bone, "done", flush=True)
            with open(os.path.join(OUT, f"study_{study}_{name}.json"), "w") as f:
                json.dump(dict(study=study, seed=SEED, spectrum=dict(
                    kvp=sp["kvp"], filters=sp["filters"], bin_edges=list(sp["bin_edges"])),
                    rows=rows), f, indent=2)


if __name__ == "__main__":
    main()
