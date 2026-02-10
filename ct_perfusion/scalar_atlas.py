"""Extract mean perfusion values from each ROI in atlas images.

Ported from scalar_atlas.m (Chris Rorden, BSD-2-Clause).
"""

from pathlib import Path

import nibabel as nib
import numpy as np


def scalar_atlas(pth: str) -> list[str]:
    """Report intensity for each ``scalar_`` image in each ``atlas_``.

    Finds all ``scalar_*.nii`` and ``atlas_*.nii`` files in *pth*, then
    for every (scalar, atlas) pair computes the mean intensity within
    each atlas ROI and writes a ``.tab`` file.

    Parameters
    ----------
    pth : str
        Directory containing ``scalar_*.nii`` and ``atlas_*.nii`` files.

    Returns
    -------
    list of str
        Paths to the generated ``.tab`` files.
    """
    pth = Path(pth)

    # Find scalar images
    scalar_files = sorted(pth.glob("scalar_*.nii"))
    if not scalar_files:
        raise FileNotFoundError(f'Unable to find "scalar_" files in {pth}')

    # Find atlas images
    atlas_files = sorted(pth.glob("atlas*.nii"))
    if not atlas_files:
        raise FileNotFoundError(f'Unable to find "atlas_" files in {pth}')

    tab_files = []

    for atlas_path in atlas_files:
        atlas_nii = nib.load(str(atlas_path))
        atlas_data = np.asanyarray(atlas_nii.dataobj).astype(np.float64)
        n_rois = int(atlas_data.max())

        for scalar_path in scalar_files:
            scalar_nii = nib.load(str(scalar_path))
            scalar_data = np.asanyarray(scalar_nii.dataobj).astype(np.float64)

            # Build output filename (strip prefixes like the MATLAB version)
            tab_name = f"{scalar_path.stem}{atlas_path.stem}.tab"
            tab_name = tab_name.replace("scalar", "")
            tab_name = tab_name.replace("_q", "")
            tab_name = tab_name.replace("color", "")
            tab_name = tab_name.replace("RAPID", "")
            tab_name = tab_name.replace("atlas", "")
            tab_name = tab_name.replace("__", "_")
            tab_path = pth / tab_name

            with open(tab_path, "w") as fid:
                fid.write("ROI\tNVOX\tMEAN\n")
                for r in range(1, n_rois + 1):
                    mask = (atlas_data == r) & ~np.isnan(scalar_data)
                    n_vox = int(mask.sum())
                    if n_vox > 0:
                        mean_val = float(np.mean(scalar_data[mask]))
                    else:
                        mean_val = float("nan")
                    fid.write(f"{r}\t{n_vox}\t{mean_val:.6f}\n")

            tab_files.append(str(tab_path))

    return tab_files
