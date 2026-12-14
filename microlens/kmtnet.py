"""Reader for KMTNet pySIS light curves (extra-credit cross-check, D19).

pySIS columns: HJD-2450000, Delta_flux, flux_err, mag, mag_err, fwhm, sky, secz.
We work in Delta_flux (difference-imaging flux, linear, native errors), so the
pipeline's reference-flux calibration never enters.
"""
import numpy as np


def read_combined(path):
    """File made of blocks '### <name>_I.pysis' followed by the pySIS table."""
    out = {}
    for blk in open(path).read().split("### ")[1:]:
        name, body = blk.split("\n", 1)
        rows = [l.replace("___", "nan").split() for l in body.strip().split("\n") if not l.startswith("#")]
        d = np.array(rows, float)
        # pySIS Delta_flux is reference - image (brighter = more negative; checked
        # against the mag column), so flip the sign to get flux that rises with A.
        out[name.replace("_I.pysis", "")] = dict(t=d[:, 0] + 2450000.0, dF=-d[:, 1], s=d[:, 2],
                                                fwhm=d[:, 5], sky=d[:, 6])
    return out


def clean(ds, err_cut=3.0):
    """Drop points the pipeline flags (fwhm <= 0) and points whose error is
    more than err_cut x the dataset median (bad frames). Returns cleaned dict
    and the number removed."""
    ok = (ds["fwhm"] > 0) & np.isfinite(ds["dF"]) & (ds["s"] > 0) & (ds["s"] < err_cut * np.median(ds["s"]))
    return {k: v[ok] for k, v in ds.items()}, int((~ok).sum())
