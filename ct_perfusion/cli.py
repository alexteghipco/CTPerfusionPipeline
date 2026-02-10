"""Command-line interface for the CT perfusion pipeline.

Designed for use inside a Docker container (XNAT Container Service)
or standalone execution.
"""

import argparse
import sys

from .pipeline import ct_rgb


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description="CT Perfusion Preprocessing Pipeline",
        epilog=(
            "Example:\n"
            "  ct-perfusion CTA_Head.nii RAPID_rCBF.nii RAPID_rCBV.nii RAPID_MTT.nii\n"
            "  ct-perfusion --mode prebet CTA_Head.nii\n"
            "  ct-perfusion --mode betted --betted-image bzCTA.nii "
            "CTA_Head.nii RAPID_rCBF.nii RAPID_MTT.nii"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )

    parser.add_argument(
        "files",
        nargs="+",
        help=(
            "NIfTI files. First file is the structural CT scan (4-D CTA or "
            "mean image). Remaining files are RGB perfusion maps."
        ),
    )
    parser.add_argument(
        "--mode",
        choices=["full", "prebet", "betted", "normalize"],
        default="full",
        help=(
            "Pipeline mode. 'full' runs everything; 'prebet' stops before "
            "BET; 'betted' resumes after manual BET; 'normalize' restarts "
            "at normalization. Default: full"
        ),
    )
    parser.add_argument(
        "--betted-image",
        default=None,
        help="Path to a brain-extracted image (used with --mode betted).",
    )
    parser.add_argument(
        "--smooth-ref",
        type=float,
        default=4.0,
        help="Smoothing (mm) for reference image during normalization. Default: 4.0",
    )
    parser.add_argument(
        "--smooth-src",
        type=float,
        default=8.0,
        help="Smoothing (mm) for source image during normalization. Default: 8.0",
    )
    parser.add_argument(
        "--fsl-dir",
        default="/usr/local/fsl",
        help="Path to FSL installation directory. Default: /usr/local/fsl",
    )
    parser.add_argument(
        "--bet-f",
        type=float,
        default=0.1,
        help="BET fractional intensity threshold (0-1). Default: 0.1",
    )

    args = parser.parse_args(argv)

    ct_rgb(
        fnms=args.files,
        mode=args.mode,
        betted_image=args.betted_image,
        smooth_ref=args.smooth_ref,
        smooth_src=args.smooth_src,
        fsl_dir=args.fsl_dir,
        bet_f=args.bet_f,
    )


if __name__ == "__main__":
    main()
