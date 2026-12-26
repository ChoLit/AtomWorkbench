import numpy as np
from scipy import ndimage

def detect_bright_peaks(image: np.ndarray, expected_max: int, percentile: float = 99.2):
    if not np.isfinite(image).all() or np.ptp(image) == 0:
        raise ValueError("没有可用的二维信号。")
    smooth = ndimage.gaussian_filter(image.astype(np.float32), 1.0) - ndimage.gaussian_filter(image.astype(np.float32), 5.0)
    local_max = smooth == ndimage.maximum_filter(smooth, size=9)
    base = np.median(smooth)
    threshold = base + max(7.413*np.median(np.abs(smooth-base)), .015*(smooth.max()-base))
    candidates = np.argwhere(local_max & (smooth > threshold))
    if candidates.size == 0:
        raise ValueError("No bright atom peaks were detected.")

    strengths = smooth[candidates[:, 0], candidates[:, 1]]
    keep = np.argsort(strengths)[::-1][:expected_max]
    peaks_yx = candidates[keep]
    return np.column_stack([peaks_yx[:, 1], peaks_yx[:, 0]]).astype(float)


