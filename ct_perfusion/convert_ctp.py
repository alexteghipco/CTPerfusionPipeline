"""Convert Siemens RGB CT-perfusion images to linear grayscale images.

Ported from convert_ctp.m (Chris Rorden, BSD-2-Clause).
"""

from pathlib import Path

import nibabel as nib
import numpy as np


def convert_ctp(
    fnm: str,
    intensity_max: float = 20,
    is_ttd: bool = False,
    mm: list[float] | None = None,
    clip: tuple[int, int] = (32, 32),
) -> str:
    """Convert a Siemens RGB CT-perfusion image to a scalar grayscale image.

    Parameters
    ----------
    fnm : str
        Path to the input RGB NIfTI image.
    intensity_max : float
        Brightest value in the output image (scaling factor).
    is_ttd : bool
        True for TTD/MTT/TTP images, False for CBF/CBV images.
        Siemens uses different RGB encoding schemes for each.
    mm : list of float, optional
        Voxel spacing [LR, AP, HF] in mm. If provided, overrides the
        image affine with isotropic spacing centered at volume center.
    clip : tuple of (int, int)
        Number of voxels to remove from (left, right) edges of the image
        to strip embedded colorbars.

    Returns
    -------
    str
        Path to the output scalar NIfTI image (``q``-prefixed).
    """
    fnm = str(fnm)
    img_nii = nib.load(fnm)
    hdr = img_nii.header
    data = np.asanyarray(img_nii.dataobj)

    # Validate RGB format.  nibabel represents NIfTI RGB (dtype code 128)
    # as a structured array with dtype [('R','u1'),('G','u1'),('B','u1')]
    # or as a 4-D uint8 array with last dim = 3.
    if data.dtype.names and set(data.dtype.names) >= {"R", "G", "B"}:
        # Structured RGB dtype
        img_r = data["R"].astype(np.float64)
        img_g = data["G"].astype(np.float64)
        img_b = data["B"].astype(np.float64)
    elif data.ndim == 4 and data.shape[-1] == 3:
        img_r = data[..., 0].astype(np.float64)
        img_g = data[..., 1].astype(np.float64)
        img_b = data[..., 2].astype(np.float64)
    else:
        # Fallback: try triplet encoding (RGBRGB along first dim)
        dim = list(img_nii.shape)
        dim[0] = dim[0] * 3
        raw = np.array(img_nii.dataobj).flatten()
        raw = raw.reshape(dim, order="F").astype(np.float64)
        img_r = raw[0::3, :, :]
        img_g = raw[1::3, :, :]
        img_b = raw[2::3, :, :]

    # Flatten for color-segment processing
    r_flat = img_r.ravel()
    g_flat = img_g.ravel()
    b_flat = img_b.ravel()

    if is_ttd:
        scalar = _ttd_rgb2scalar(r_flat, g_flat, b_flat)
    else:
        scalar = _cbfd_rgb2scalar(r_flat, g_flat, b_flat)

    # Normalize to intensity_max
    mx = scalar.max()
    if mx > 0:
        scalar = scalar * intensity_max / mx

    # Reshape to original 3-D volume
    orig_shape = img_r.shape
    scalar = scalar.reshape(orig_shape)

    # Flip first axis (matches MATLAB flip(img,1))
    scalar = np.flip(scalar, axis=0)

    # Clip left/right edges to remove colorbars
    if clip is not None and len(clip) == 2:
        scalar = scalar[clip[1] : scalar.shape[0] - clip[0], :, :]

    # Build output header
    out_affine = img_nii.affine.copy()
    if mm is not None and len(mm) == 3:
        out_affine = np.array(
            [
                [-mm[0], 0, 0, 0],
                [0, mm[1], 0, 0],
                [0, 0, mm[2], 0],
                [0, 0, 0, 1],
            ],
            dtype=np.float64,
        )
        # Center origin at volume center
        vx = np.array([-scalar.shape[0], -scalar.shape[1], -scalar.shape[2], 2]) * 0.5
        origin = vx @ out_affine.T
        out_affine[:, 3] = origin

    out_nii = nib.Nifti1Image(scalar.astype(np.float32), out_affine)

    p = Path(fnm)
    out_path = str(p.parent / f"q{p.stem}{p.suffix}")
    nib.save(out_nii, out_path)
    return out_path


def _cbfd_rgb2scalar(
    r: np.ndarray, g: np.ndarray, b: np.ndarray
) -> np.ndarray:
    """Convert Siemens RGB color scheme for CBF/CBV to scalar intensity.

    Implements 6 color segments matching the MATLAB cbfd_rgb2scalarSub.
    """
    s = np.zeros(r.shape, dtype=np.float64)

    # Segment 2: indices 23..42
    idx = (r > g) & (b > g)
    s[idx] = ((-r[idx] + b[idx] + g[idx] - 4) * (19.0 / 122.0)) + 23

    # Segment 1: indices 1..22 (overwrites segment 2 where G <= 1)
    idx = g <= 1
    s[idx] = (r[idx] + b[idx] - 122) * (22.0 / 68.0)

    # Segment 3: indices 42..78
    idx = g == r
    s[idx] = ((b[idx] - 130) * (35.0 / 123.0)) + 43

    # Segment 4: indices 79..158
    idx = (g > r) & (b > 0)
    s[idx] = ((r[idx] + g[idx] - b[idx] + 124) * (79.0 / 503.0)) + 79

    # Segment 5: indices 159..229
    idx = b < 1
    s[idx] = ((r[idx] - 128) * (70.0 / 126.0)) + 159

    # Segment 6: indices 230..254
    idx = (r > g) & (r > b)
    s[idx] = ((-r[idx] - g[idx] + b[idx] + 495) * (24.0 / 270.0)) + 230

    # Set black voxels to 0
    s[(r + g + b) < 1] = 0
    s[s < 0] = 0

    return s


def _ttd_rgb2scalar(
    r: np.ndarray, g: np.ndarray, b: np.ndarray
) -> np.ndarray:
    """Convert Siemens RGB color scheme for MTT/TTP to scalar intensity.

    Implements 4 color segments matching the MATLAB ttd_rgb2scalarSub.
    """
    s = np.zeros(r.shape, dtype=np.float64)

    # Segment 1: blue > 0, indices 1..63
    idx = (g <= 64) & (b > 0)
    s[idx] = (-r[idx] + g[idx] + b[idx] + 4) * 0.245

    # Segment 2: blue > 0, indices 64..127
    idx = (g > 64) & (b > 0)
    s[idx] = ((-r[idx] + g[idx] - b[idx]) * 0.125786164) + 95.3

    # Segment 3: blue = 0, indices 128..191
    idx = (g > 252) & (b == 0)
    s[idx] = (r[idx] * 0.252) + 127.75

    # Segment 4: blue = 0, indices 192..254 (Green Decay)
    idx = (r > 252) & (b == 0)
    s[idx] = ((255 - g[idx]) * 0.247) + 191.75

    # Set black voxels to 0
    s[(r + g + b) < 1] = 0
    s[s < 0] = 0

    return s
