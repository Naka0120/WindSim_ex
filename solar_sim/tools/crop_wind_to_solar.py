"""Crop the supplied wind screenshots to the approximate solar map footprint."""
from pathlib import Path

from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "wind_image" / "output_images_range"
DESTINATION = ROOT / "wind_image" / "cropped_solar_range"
# Approximate match from compare_wind_solar.py (left, top, right, bottom).
# These pixels are specific to the provided 1920 x 1061 screenshots.
CROP = (675, 292, 1099, 734)
EXPECTED_SIZE = (1920, 1061)


def main():
    files = sorted(SOURCE.glob("*.png"))
    if not files:
        raise FileNotFoundError(f"No PNG images found in {SOURCE}")
    DESTINATION.mkdir(parents=True, exist_ok=True)
    for path in files:
        with Image.open(path) as image:
            if image.size != EXPECTED_SIZE:
                raise ValueError(f"Unexpected image dimensions for {path}: {image.size}")
            target = DESTINATION / path.name
            if target.exists():
                raise FileExistsError(f"Refusing to overwrite {target}")
            image.crop(CROP).save(target)
            print(target)


if __name__ == "__main__":
    main()
