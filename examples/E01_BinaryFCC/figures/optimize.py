"""Encode web copies of the five E01 plots from a completed offline replay."""
import argparse
from pathlib import Path

from PIL import Image


# Full-resolution morphology uses a uniform RGB grid with bounded channel error.
# The other panels contain mostly vector-like line work and are encoded exactly.
FIGURES = (
    ("opening/primary.png", "primary.webp", 28),
    ("timeline/warm_cluster_timeline.png", "timeline.webp", 31),
    ("physics/local_exchange.png", "exchange.webp", None),
    ("figures/evolution.png", "evolution.webp", None),
    ("figures/cutoff_profile.png", "cutoff_profile.webp", None),
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--renders", type=Path, required=True, help="Directory containing the raw figure outputs")
    parser.add_argument("--output", type=Path, required=True, help="Web image destination")
    args = parser.parse_args()
    for source, target, _ in FIGURES:
        if not (args.renders / source).is_file():
            parser.error(f"Missing render {source}")
        if (args.output / target).exists():
            parser.error(f"Web image already exists: {args.output / target}")

    args.output.mkdir(parents=True, exist_ok=True)
    for source, target, intervals in FIGURES:
        with Image.open(args.renders / source) as raw:
            picture = raw.convert("RGB")
        if intervals is not None:
            palette = [round(255 * round(level * intervals / 255) / intervals) for level in range(256)]
            picture = picture.point(palette * 3)
        picture.save(args.output / target, "WEBP", lossless=True, quality=100, method=6)
        print(f"{target}  {picture.width} x {picture.height}")


if __name__ == "__main__":
    main()
