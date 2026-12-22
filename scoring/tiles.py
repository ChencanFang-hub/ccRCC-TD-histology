"""Coordinate selection for the three Zeiss series. Supply an RGB thumbnail of the selected scene."""

from typing import NamedTuple
from PIL import Image


class Bounds(NamedTuple):
    x: int
    y: int
    w: int
    h: int


def resize(rgb):
    return Image.fromarray(rgb).resize((256, 256), Image.Resampling.BILINEAR)


def filter_grid(thumb, bounds, wh):
    import cv2
    import numpy as np
    from itertools import product

    sat = cv2.medianBlur(cv2.cvtColor(thumb, cv2.COLOR_RGB2HSV)[:, :, 1], 7)
    mask = cv2.morphologyEx(
        (sat > 8).astype("uint8") * 255, cv2.MORPH_CLOSE, np.ones((4, 4), np.uint8)
    )
    sy, sx = np.asarray(mask.shape) / [bounds.h, bounds.w]
    coords = [
        (bounds.x + x, bounds.y + y)
        for y, x in product(
            range(0, bounds.h - wh[1] + 1, wh[1]), range(0, bounds.w - wh[0] + 1, wh[0])
        )
        if any(
            mask[
                min(mask.shape[0] - 1, int((y + dy * wh[1]) * sy)),
                min(mask.shape[1] - 1, int((x + dx * wh[0]) * sx)),
            ]
            > 0
            for dx, dy in product((0.25, 0.75), repeat=2)
        )
    ]
    return np.asarray(coords, dtype=np.int64).reshape(-1, 2), mask
