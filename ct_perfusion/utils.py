"""Shared utility functions for the CT perfusion pipeline.

Ported from helper functions in ct_rgb.m (Chris Rorden, BSD-2-Clause).
"""

import os
import shutil
import subprocess
from pathlib import Path

import nibabel as nib
import numpy as np


def set_origin(fnm: str) -> None:
    """Set image origin to center of mass.

    CT images use the scanner table center (near abdomen) as origin.
    SPM/ANTs expects the origin near the anterior commissure.  This
    function shifts the affine so that (0,0,0) maps to the image
    center-of-mass, which is a reasonable approximation for brain CT.

    The file is modified in-place.

    Parameters
    ----------
    fnm : str
        Path to a NIfTI image.
    """
    nii = nib.load(fnm)
    img = np.asanyarray(nii.dataobj).astype(np.float64)

    # Shift so minimum is 0, replace NaN with 0
    img = img - img.min()
    img[np.isnan(img)] = 0

    total = img.sum()
    if total == 0:
        return  # all-zero image, nothing to do

    # Compute center-of-mass in voxel coordinates (1-indexed like MATLAB)
    coi_vox = np.ones(4)
    # Dimension 0
    coi_vox[0] = np.sum(
        np.sum(img, axis=(1, 2)) * np.arange(1, img.shape[0] + 1)
    ) / total
    # Dimension 1
    coi_vox[1] = np.sum(
        np.sum(img, axis=(0, 2)) * np.arange(1, img.shape[1] + 1)
    ) / total
    # Dimension 2
    coi_vox[2] = np.sum(
        np.sum(img, axis=(0, 1)) * np.arange(1, img.shape[2] + 1)
    ) / total

    # Convert voxel COM to mm using the affine
    affine = nii.affine.copy()
    xyz_mm = affine @ coi_vox

    # Shift origin so COM is at (0,0,0)
    affine[0, 3] -= xyz_mm[0]
    affine[1, 3] -= xyz_mm[1]
    affine[2, 3] -= xyz_mm[2]

    # Save with updated affine (preserve data)
    out_nii = nib.Nifti1Image(nii.dataobj, affine, nii.header)
    nib.save(out_nii, fnm)


def thresh(fnm: str, offset: float = 40, upper: float = 100) -> str:
    """Threshold a structural CT image for brain extraction.

    Adds *offset* to intensities, then zeros out voxels outside
    ``[0, upper + offset]``.  Writes output with ``z`` prefix.

    Parameters
    ----------
    fnm : str
        Path to the input structural NIfTI image.
    offset : float
        Value added to all intensities before clamping.
    upper : float
        Upper HU threshold (before offset).

    Returns
    -------
    str
        Path to the thresholded output image (``z``-prefixed).
    """
    nii = nib.load(fnm)
    img = np.asanyarray(nii.dataobj).astype(np.float64)

    img = img + offset
    img[img < 0] = 0
    img[img > (upper + offset)] = 0

    p = Path(fnm)
    out_path = str(p.parent / f"z{p.stem}{p.suffix}")
    out_nii = nib.Nifti1Image(img.astype(np.float32), nii.affine, nii.header)
    nib.save(out_nii, out_path)
    return out_path


def run_bet(
    fnm: str,
    fsl_dir: str = "/usr/local/fsl",
    f_value: float = 0.1,
    g_value: float = 0.0,
    robust: bool = False,
) -> str:
    """Run FSL BET (Brain Extraction Tool) on a NIfTI image.

    Parameters
    ----------
    fnm : str
        Path to the input NIfTI image.
    fsl_dir : str
        Path to FSL installation directory.
    f_value : float
        Fractional intensity threshold (0 < f < 1).  Smaller values
        give larger brain estimates.
    g_value : float
        Vertical gradient in fractional intensity threshold.
    robust : bool
        If True, use BET's robust brain centre estimation (``-R``).

    Returns
    -------
    str
        Path to the brain-extracted output image (``b``-prefixed).
    """
    fnm = str(fnm)
    if " " in fnm:
        raise ValueError(f'FSL does not allow spaces in file paths: "{fnm}"')

    p = Path(fnm)
    out_path = str(p.parent / f"b{p.stem}{p.suffix}")

    bet_cmd = str(Path(fsl_dir) / "bin" / "bet")

    env = os.environ.copy()
    env["FSLDIR"] = fsl_dir
    env["FSLOUTPUTTYPE"] = "NIFTI"

    cmd = [bet_cmd, fnm, out_path, "-f", str(f_value), "-g", str(g_value)]
    if robust:
        cmd.append("-R")

    print(f"Running BET: {' '.join(cmd)}")
    subprocess.run(cmd, env=env, check=True)

    return out_path


def find_package_data(subdir: str) -> Path:
    """Locate a data subdirectory shipped with the package.

    Looks for *subdir* relative to the package root (one level above
    ``ct_perfusion/``).

    Parameters
    ----------
    subdir : str
        Subdirectory name, e.g. ``"template"`` or ``"atlas"``.

    Returns
    -------
    Path
        Absolute path to the directory.
    """
    pkg_root = Path(__file__).resolve().parent.parent
    data_dir = pkg_root / subdir
    if not data_dir.is_dir():
        raise FileNotFoundError(f"Cannot find package data directory: {data_dir}")
    return data_dir
