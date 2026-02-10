"""Main CT perfusion preprocessing pipeline.

Ported from ct_rgb.m (Chris Rorden / A. Teghipco, BSD-2-Clause).
Replaces SPM12 with ANTsPy for registration and normalization.
"""

import gzip
import shutil
from pathlib import Path

import ants
import nibabel as nib
import numpy as np

from .convert_ctp import convert_ctp
from .scalar_atlas import scalar_atlas
from .utils import find_package_data, run_bet, set_origin, thresh


def ct_rgb(
    fnms: list[str],
    mode: str = "full",
    betted_image: str | None = None,
    smooth_ref: float = 4.0,
    smooth_src: float = 8.0,
    fsl_dir: str = "/usr/local/fsl",
    bet_f: float = 0.1,
) -> None:
    """Run the CT perfusion preprocessing pipeline.

    Parameters
    ----------
    fnms : list of str
        File paths.  The first element is the structural CT scan (4-D CTA
        or a pre-computed mean).  Remaining elements are RGB perfusion
        maps (CBF, CBV, MTT, Tmax).
    mode : str
        Pipeline entry point:

        - ``"full"`` – run the entire pipeline.
        - ``"prebet"`` – stop before brain extraction (produce thresholded
          ``z``-prefixed image for manual BET).
        - ``"betted"`` – resume after manual brain extraction.  The first
          element of *fnms* must be the brain-extracted image.
        - ``"normalize"`` – restart at the normalization step.  The first
          element of *fnms* must be the brain-extracted image.
    betted_image : str, optional
        Explicit path to a brain-extracted image.  Used when
        ``mode="betted"``.  If not provided, ``fnms[0]`` is assumed to
        be the betted image.
    smooth_ref : float
        Smoothing (mm) applied to the reference image during
        normalization.
    smooth_src : float
        Smoothing (mm) applied to the source image during normalization.
    fsl_dir : str
        Path to the FSL installation directory.
    bet_f : float
        BET fractional intensity threshold.
    """
    mode = mode.lower()
    if mode not in ("full", "prebet", "betted", "normalize"):
        raise ValueError(f"Invalid mode: {mode!r}")

    # --- Resolve structural image ---
    if mode in ("full", "prebet"):
        struct = _mean_struct(fnms[0])
    elif mode == "betted":
        struct = betted_image or fnms[0]
        struct = _ensure_unzipped(struct)
        if not Path(struct).is_file():
            raise FileNotFoundError(
                f"Brain-extracted image not found: {struct}"
            )
    else:  # normalize
        struct = fnms[0]

    # --- Brain extraction ---
    if mode == "full":
        struct = _ct_bet(struct, fsl_dir=fsl_dir, bet_f=bet_f)
    elif mode == "prebet":
        thresh(struct)
        print(
            "Pre-BET pipeline complete.  Inspect the z-prefixed image, "
            "run BET manually, then re-run with mode='betted'."
        )
        return
    elif mode == "betted":
        set_origin(struct)

    # --- RGB → scalar conversion + coregistration ---
    if mode != "normalize":
        _rgb2scalar(fnms[1:], struct)

    # --- Normalization: warp template & atlas to patient space ---
    _norm_template_to_ct(struct, smooth_ref, smooth_src)

    # --- Extract ROI statistics ---
    scalar_atlas(str(Path(fnms[0]).parent))


# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------


def _ensure_unzipped(fnm: str) -> str:
    """Decompress a ``.nii.gz`` file if needed, return the ``.nii`` path."""
    fnm = str(fnm)
    if fnm.endswith(".gz"):
        out = fnm[:-3]
        if not Path(out).is_file():
            with gzip.open(fnm, "rb") as f_in:
                with open(out, "wb") as f_out:
                    shutil.copyfileobj(f_in, f_out)
        return out
    if not Path(fnm).is_file() and Path(fnm + ".gz").is_file():
        with gzip.open(fnm + ".gz", "rb") as f_in:
            with open(fnm, "wb") as f_out:
                shutil.copyfileobj(f_in, f_out)
    return fnm


def _mean_struct(fnm: str) -> str:
    """Compute mean structural image from a 4-D CTA scan.

    If the input is already 3-D, it is returned as-is.  For 4-D data,
    ANTsPy motion correction is used to align volumes before averaging.
    The output is saved with a ``mean`` prefix.

    Parameters
    ----------
    fnm : str
        Path to the structural NIfTI (3-D or 4-D).

    Returns
    -------
    str
        Path to the (possibly newly created) mean image.
    """
    nii = nib.load(fnm)
    if nii.ndim <= 3:
        return fnm  # already a 3-D volume

    # 4-D: use ANTsPy motion correction to align, then average
    img_4d = ants.image_read(fnm)

    # Split into list of 3-D volumes
    volumes = ants.ndimage_to_list(img_4d)

    # Use first volume as reference, register each volume to it
    ref = volumes[0]
    aligned = [ref]
    for vol in volumes[1:]:
        tx = ants.registration(
            fixed=ref,
            moving=vol,
            type_of_transform="Rigid",
            verbose=False,
        )
        aligned.append(tx["warpedmovout"])

    # Average all aligned volumes
    mean_img = aligned[0].clone()
    arr = np.stack([a.numpy() for a in aligned], axis=-1)
    mean_arr = arr.mean(axis=-1)
    mean_img = mean_img.new_image_like(mean_arr)

    p = Path(fnm)
    out_path = str(p.parent / f"mean{p.stem}{p.suffix}")
    ants.image_write(mean_img, out_path)
    return out_path


def _ct_bet(fnm: str, fsl_dir: str, bet_f: float) -> str:
    """Threshold and brain-extract a structural CT image.

    Parameters
    ----------
    fnm : str
        Path to the structural image.
    fsl_dir : str
        FSL installation path.
    bet_f : float
        BET fractional intensity threshold.

    Returns
    -------
    str
        Path to the brain-extracted image.
    """
    threshed = thresh(fnm)
    betted = run_bet(threshed, fsl_dir=fsl_dir, f_value=bet_f)
    set_origin(betted)
    return betted


def _rgb2scalar(fnms_rgb: list[str], struct: str) -> list[str]:
    """Convert RGB perfusion images to scalar and coregister to structural.

    Parameters
    ----------
    fnms_rgb : list of str
        Paths to RGB perfusion NIfTI images.
    struct : str
        Path to the structural (brain-extracted) image.

    Returns
    -------
    list of str
        Paths to the coregistered scalar images.
    """
    results = []
    for fnm in fnms_rgb:
        name = Path(fnm).stem.upper()

        # Determine modality from filename
        if "MTT" in name or "TMAX" in name or "CBF" in name or "CBV" in name:
            scalar_path = convert_ctp(
                fnm, intensity_max=20, is_ttd=False, mm=None, clip=(32, 32)
            )
        else:
            raise ValueError(
                f"RGB filenames must contain MTT, Tmax, CBF, or CBV: {fnm}"
            )

        set_origin(scalar_path)
        coreg_path = _coreg(scalar_path, struct, prefix="scalar_")
        results.append(coreg_path)

    return results


def _coreg(src: str, ref: str, prefix: str = "r") -> str:
    """Coregister source image to reference using ANTsPy rigid registration.

    Parameters
    ----------
    src : str
        Path to the source (moving) image.
    ref : str
        Path to the reference (fixed) image.
    prefix : str
        Output filename prefix.

    Returns
    -------
    str
        Path to the coregistered output image.
    """
    fixed = ants.image_read(ref)
    moving = ants.image_read(src)

    tx = ants.registration(
        fixed=fixed,
        moving=moving,
        type_of_transform="Rigid",
        verbose=False,
    )

    p = Path(src)
    out_path = str(p.parent / f"{prefix}{p.stem}{p.suffix}")
    ants.image_write(tx["warpedmovout"], out_path)
    return out_path


def _norm_template_to_ct(
    struct: str, smooth_ref: float = 4.0, smooth_src: float = 8.0
) -> list[str]:
    """Normalize template and atlases to patient space using ANTsPy.

    Registers the CT template to the patient structural image, then
    applies the transform to all atlas files using nearest-neighbor
    interpolation to preserve discrete ROI labels.

    Parameters
    ----------
    struct : str
        Path to the patient's brain-extracted structural image.
    smooth_ref : float
        Gaussian smoothing sigma (mm) for the reference (patient) image.
    smooth_src : float
        Gaussian smoothing sigma (mm) for the source (template) image.

    Returns
    -------
    list of str
        Paths to the warped atlas files in patient space.
    """
    template_dir = find_package_data("template")
    atlas_dir = find_package_data("atlas")

    template_path = template_dir / "ct.nii"
    if not template_path.is_file():
        raise FileNotFoundError(f"CT template not found: {template_path}")

    # Find all atlas files
    atlas_files = sorted(atlas_dir.glob("*.nii"))
    if not atlas_files:
        raise FileNotFoundError(f"No atlas files found in {atlas_dir}")

    struct_dir = Path(struct).parent

    # Copy atlas files to the subject directory
    local_atlases = []
    for af in atlas_files:
        dest = struct_dir / af.name
        shutil.copy2(str(af), str(dest))
        local_atlases.append(dest)

    # Load images
    fixed = ants.image_read(struct)
    template = ants.image_read(str(template_path))

    # Apply smoothing
    if smooth_ref > 0:
        fixed_smooth = ants.smooth_image(fixed, smooth_ref, sigma_in_physical_coordinates=True)
    else:
        fixed_smooth = fixed

    if smooth_src > 0:
        template_smooth = ants.smooth_image(template, smooth_src, sigma_in_physical_coordinates=True)
    else:
        template_smooth = template

    # Register template to patient space (SyN = nonlinear)
    tx = ants.registration(
        fixed=fixed_smooth,
        moving=template_smooth,
        type_of_transform="SyN",
        verbose=False,
    )

    # Apply transform to each atlas with nearest-neighbor interpolation
    warped_atlases = []
    for atlas_local in local_atlases:
        atlas_img = ants.image_read(str(atlas_local))
        warped = ants.apply_transforms(
            fixed=fixed,
            moving=atlas_img,
            transformlist=tx["fwdtransforms"],
            interpolator="nearestNeighbor",
        )
        # Remove unwarped copy, write warped with atlas_ prefix
        atlas_local.unlink()
        out_path = struct_dir / f"atlas_{atlas_local.name}"
        ants.image_write(warped, str(out_path))
        warped_atlases.append(str(out_path))

    return warped_atlases
